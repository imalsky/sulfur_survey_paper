"""NIRCam grism wavelength maps: ours against the maps the published pass-bar references were binned on.

usage: nircam_wavelength.py measure PAPER_DIR SHIFTS_CSV > nircam_wavelength.log
       nircam_wavelength.py pin PAPER_DIR OUT_DIR > pin_references.log

Our map is Eureka! 1.4's built-in polynomial (`poly_wavelength True` in templates/nircam/S3.ecf), a function of the
detector column only; jwst's WAVELENGTH array is not read. The other maps, evaluated at the same column:
- CRDS specwcs files of TSGRISM F322W2 / F444W (crds_specwcs_history.log), through stdatamodels'
  NIRCAMForwardRowGrismDispersion with the source at XREF_SCI, YREF_SCI (visit_headers.csv: 1581/858, 35 for every
  visit, no x offset), as jwst's assign_wcs and extract_2d do. No barycentric term: jwst multiplies by
  1/(1 + VELOSYS/c), under 0.5 nm here (|VELOSYS| <= 29.8 km/s); the known-answer test applies it.
- SPARTA's hard-coded maps (one wavelength per subarray column, indexed as the SCI columns in optimal_extract.py):
  commit 994883815b (2023-02-01) and 207d2a24b7 (2024-05-14, "Updating NIRCam wavelength solutions to new JWST
  pipeline values").
`measure` prints which map our Stage 3 spectra and the WASP-39b record are on, the known-answer test, the maps by
column, the coverage test of the outermost bins, and the shift and depth change of each reference under the map it
was binned on (SHIFTS_CSV: one row per bin).
`pin` moves the edges of the references whose map differs from ours onto our map, column for column.
Downloads are in downloads/ beside this script: run it with python -I.
"""

import io
import sys
import zipfile
from pathlib import Path

import asdf
import h5py
import numpy as np
import pandas as pd
from stdatamodels.jwst.transforms.models import NIRCAMForwardRowGrismDispersion

HERE = Path(__file__).resolve().parent
SPECWCS = HERE / "downloads" / "crds_specwcs"
SPARTA = HERE / "downloads"
NM = 1e3
PPM = 1e6
NCOL = 2048
REF_COLS = 4  # reference columns at each end of the detector
XREF = {"F322W2": 1581.0, "F444W": 858.0}  # visit_headers.csv, every visit
YREF = 35.0
TRACE_ROW = 34.0  # the pipeline map does not change along a column (wave_check.log: 0.000 nm over rows 25-43)
BAND = {"F322W2": (15, 1709), "F444W": (738, 2000)}  # our xwindow (targets.toml), columns used
CRDS = {  # filter: file, operational dates (crds_specwcs_history.log)
    "F322W2": [
        ("0060", "to 2023-08-24"),
        ("0132", "2023-08-24 to 09-08"),
        ("0176", "2023-09-08 to 2025-12-22"),
        ("0228", "2025-12-22 to 2026-02-19"),
        ("0259", "2026-02-19 to 08-04, jwst_1535"),
        ("0284", "from 2026-08-04"),
    ],
    "F444W": [
        ("0059", "to 2023-08-24"),
        ("0136", "2023-08-24 to 09-08"),
        ("0190", "2023-09-08 to 2025-12-22"),
        ("0242", "2025-12-22 to 2026-08-04, jwst_1535"),
        ("0298", "from 2026-08-04"),
    ],
}
SPARTA_COMMITS = {"994883815b": "SPARTA 2023-02-01", "207d2a24b7": "SPARTA 2024-05-14"}
BIN_EDGE_DECIMALS = 6  # reduce.py's rounding of the edges it writes for Eureka!
C_M_S = 299792458.0

# Each reference, the map it was binned on, and the source of that statement.
REFS = [
    (
        "WASP-39b_F322W2",
        "WASP-39b/F322W2_R100.csv",
        "eureka",
        "M: the ERS record's wave_1d (Zenodo 10161743, NIRCam_F322W2_Spectra.h5) equals Eureka!'s cubic to 2e-4 nm",
    ),
    (
        "HD209458b_F322W2",
        "HD209458b/F322W2_Xue.csv",
        "crds_0060",
        "I: bin 2.36-2.40 um is filled, which the polynomial cannot fill (section 4); cross_reduction_test.log: "
        "a = 0.70 against SPARTA, 0.65 against Maguire et al. (old map a = 1; calibrations 1.10 and -0.25), so "
        "not the polynomial; old map within the test's systematic error (blue-end edges uncertain by about 15 nm)",
    ),
    (
        "HD209458b_F444W",
        "HD209458b/F444W_Xue.csv",
        "crds_0059",
        "I, inferred only: the same Eureka! run as F322W2 (Xue et al. 2024 state no map); no F444W test "
        "discriminates (coverage equal, the cross test fails its calibration)",
    ),
    (
        "HD189733b_F322W2",
        "HD189733b/F322W2_Zhang.csv",
        "sparta_207d2a24b7",
        "I: Zhang et al. 2025 (SPARTA) corrected the pre-Sept-2023 map; SPARTA's only update is 207d2a24b7",
    ),
    ("HD189733b_F444W", "HD189733b/F444W_Zhang.csv", "sparta_207d2a24b7", "I: as F322W2"),
    (
        "WASP-80b_F322W2",
        "WASP-80b/F322W2_Triantafillides.csv",
        "eureka",
        "M: Zenodo 25105532 S3_WASP80b_transit_F322W2.ecf, poly_wavelength True",
    ),
    (
        "WASP-80b_F444W",
        "WASP-80b/F444W_Triantafillides.csv",
        "eureka",
        "M: Zenodo 25105532 S3_WASP80b_transit_LW_F444W.ecf, poly_wavelength True",
    ),
    (
        "WASP-107b_F322W2",
        "WASP-107b/F322W2_Welbanks.csv",
        "eureka",
        "M: Zenodo 10780449 S3_WASP107b_transit_F322W2.ecf, poly_wavelength True (Eureka! 0.9)",
    ),
    (
        "WASP-107b_F444W",
        "WASP-107b/F444W_Welbanks.csv",
        "eureka",
        "M: Zenodo 10780449 S3_WASP107b_transit_F444W.ecf, poly_wavelength True (Eureka! 0.9)",
    ),
    (
        "GJ3470b_F322W2",
        "GJ3470b/F322W2_R100.csv",
        "eureka",
        "I: Pegasus (fiducial; code not public, paper states no map, starts from rateints, which carry no "
        "wavelength array) bins the same columns as Eureka!'s polynomial for WASP-107b (cross_reduction_test.log)",
    ),
    ("GJ3470b_F444W", "GJ3470b/F444W_R100.csv", "eureka", "I: as F322W2"),
]
# The bound where the map is inferred by transfer: the shift if it were the pre-Sept-2023 CRDS map instead.
BOUND = {"GJ3470b_F322W2": "crds_0060", "GJ3470b_F444W": "crds_0059"}
OUR_S3 = {  # Stage 3 spectra of our two NIRCam runs on disk (glob under data/inhouse_reductions)
    "F322W2": "WASP-39b_F322W2/nrcalong/Stage3/*/ap*/S3_*_SpecData.h5",
    "F444W": "HD189733b_F444W/nrcalong/Stage3/*/ap*/S3_*_SpecData.h5",
}
ERS_ZIP = "records/published_spectra/raw/zenodo_10161743/ERS_DataSynthesis_Zenodo.zip"
ERS_MEMBER = "ZENODO/1_TIME_SERIES_SPECTRA/NIRCam_F322W2_Spectra.h5"


def eureka(filt: str, x: np.ndarray) -> np.ndarray:
    """Eureka! 1.4's map (S3_data_reduction/nircam.py; unchanged since commits 42130db230/212fedfead, Oct 2022), um."""
    if filt == "F322W2":
        xp = (x - 1571) / 1000
        return (
            3.9269369110332657 + 0.9811653393151226 * xp + 0.001666535535484272 * xp**2 - 0.002874123523765872 * xp**3
        )
    xp = (x - 852.0756) / 1000
    return 3.928041104137344 + 0.979649332832983 * xp


def crds_map(filt: str, num: str, x: np.ndarray, velosys: float = 0.0) -> np.ndarray:
    """Order-1 wavelength of the CRDS specwcs file at column x (full frame, 0-based), um."""
    with asdf.open(SPECWCS / f"jwst_nircam_specwcs_{num}.asdf") as af:
        t = af.tree
        inst = t["meta"]["instrument"]
        if inst["filter"] != filt or inst["pupil"] != "GRISMR" or inst["module"] != "A":
            raise SystemExit(f"specwcs {num} is not GRISMR {filt} module A")
        model = NIRCAMForwardRowGrismDispersion(
            list(t["orders"]),
            lmodels=t["displ"],
            xmodels=t["dispx"],
            ymodels=t["dispy"],
            inv_lmodels=t.get("invdispl"),
            inv_xmodels=t.get("invdispx"),
            inv_ymodels=t.get("invdispy"),
        )
        n = x.size
        wave = model(x, np.full(n, TRACE_ROW), np.full(n, XREF[filt]), np.full(n, YREF), np.ones(n))[2]
    return np.asarray(wave, dtype=np.float64) / (1 + velosys / C_M_S)


def sparta_map(filt: str, commit: str, x: np.ndarray) -> np.ndarray:
    """SPARTA's map at integer or fractional column x, um; NaN on the reference columns its F444W files leave at 0."""
    table = np.load(SPARTA / f"sparta_{commit}" / f"{filt}_wavelength_solution.npy", allow_pickle=False)
    table = np.asarray(table, dtype=np.float64)
    if table.shape != (NCOL,):
        raise SystemExit(f"SPARTA {commit} {filt}: not {NCOL} values")
    table[table == 0] = np.nan
    cols = np.arange(NCOL, dtype=np.float64)
    good = np.isfinite(table)
    if not (np.all(good[REF_COLS:-REF_COLS]) and np.all(np.diff(table[good]) > 0)):
        raise SystemExit(f"SPARTA {commit} {filt}: not increasing over columns {REF_COLS}-{NCOL - REF_COLS - 1}")
    return np.interp(x, cols[good], table[good], left=np.nan, right=np.nan)


def solution(filt: str, name: str, x: np.ndarray) -> np.ndarray:
    """Any map by name: eureka, crds_NNNN, sparta_<commit>."""
    if name == "eureka":
        return eureka(filt, x)
    if name.startswith("crds_"):
        return crds_map(filt, name[5:], x)
    if name.startswith("sparta_"):
        return sparta_map(filt, name[7:], x)
    raise SystemExit(f"unknown map {name}")


def candidates(filt: str) -> list[tuple[str, str]]:
    """Every map of a filter with its label."""
    out = [(f"crds_{n}", f"CRDS specwcs_{n} ({when})") for n, when in CRDS[filt]]
    return out + [(f"sparta_{c}", label) for c, label in SPARTA_COMMITS.items()]


def column_of(filt: str, name: str, wave: np.ndarray) -> np.ndarray:
    """Fractional column where map `name` reads `wave` (NaN outside the detector)."""
    x = np.arange(NCOL, dtype=np.float64)
    w = solution(filt, name, x)
    good = np.isfinite(w)
    if not np.all(np.diff(w[good]) > 0):
        raise SystemExit(f"{name} {filt} is not increasing over the detector")
    return np.interp(wave, w[good], x[good], left=np.nan, right=np.nan)


def known_answer() -> None:
    """specwcs_0259 with WASP-39b 1366/2's VELOSYS against the WAVELENGTH array jwst 2.0.1 wrote (wave_check.log)."""
    logged = {
        4: -0.31,
        100: -0.82,
        300: -1.66,
        500: -2.24,
        700: -2.61,
        900: -2.81,
        1100: -2.88,
        1300: -2.85,
        1500: -2.77,
        1700: -2.69,
        1723: -2.68,
    }
    x = np.array(sorted(logged), dtype=np.float64)
    ours = (crds_map("F322W2", "0259", x, velosys=28691.7) - eureka("F322W2", x)) * NM
    print("1. Known-answer test: specwcs_0259 evaluated here (VELOSYS 28691.7 m/s, visit_headers.csv) minus")
    print("   Eureka!'s cubic, against the jwst 2.0.1 calints of the pilot")
    print("   (baseline_nircam/pilot_f322w2/logs/wave_check.log)")
    for xi, d in zip(x, ours, strict=True):
        ref = logged[int(xi)]
        print(f"   x {int(xi):4d}: here {d:+6.2f} nm, calints {ref:+6.2f} nm, difference {d - ref:+5.2f}")
    worst = np.max(np.abs(ours - np.array([logged[int(v)] for v in x])))
    print(f"   largest difference {worst:.3f} nm (the log prints 2 decimals)\n")


def by_column() -> None:
    """Each map minus ours, by column, over the columns we extract."""
    print("2. Each map minus ours (Eureka! polynomial) at the same detector column, nm. dlam/dx: our dispersion.")
    for filt in ("F322W2", "F444W"):
        lo, hi = BAND[filt]
        cols = np.unique(np.r_[np.arange(lo, hi, 100), hi - 1]).astype(np.float64)
        allc = np.arange(lo, hi, dtype=np.float64)
        ours = eureka(filt, cols)
        disp = np.gradient(eureka(filt, allc), allc) * NM
        print(
            f"   {filt}, columns {lo}-{hi - 1} ({eureka(filt, np.array([lo]))[0]:.4f}-"
            f"{eureka(filt, np.array([hi - 1.0]))[0]:.4f} um), dlam/dx {disp.min():.3f}-{disp.max():.3f} nm per column"
        )
        names = candidates(filt)
        print("        x   ours um  " + "  ".join(f"{n.split('_')[1][:7]:>8s}" for n, _ in names))
        diffs = {n: (solution(filt, n, cols) - ours) * NM for n, _ in names}
        for i, c in enumerate(cols):
            print(f"     {int(c):4d}  {ours[i]:.4f}  " + "  ".join(f"{diffs[n][i]:+8.2f}" for n, _ in names))
        for n, label in names:
            d = (solution(filt, n, allc) - eureka(filt, allc)) * NM
            print(
                f"     {label}: {d.min():+.2f} to {d.max():+.2f} nm over the band, "
                f"{np.min(d / disp):+.2f} to {np.max(d / disp):+.2f} columns"
            )
        print()


def statement_check() -> None:
    """Zhang et al. 2025's '~30 nm before September 2023', on the maps themselves."""
    print("3. The pre- and post-September-2023 maps against each other, over the columns we extract, nm")
    for filt, old, new in (
        ("F322W2", "crds_0060", "crds_0176"),
        ("F444W", "crds_0059", "crds_0190"),
        ("F322W2", "sparta_994883815b", "sparta_207d2a24b7"),
        ("F444W", "sparta_994883815b", "sparta_207d2a24b7"),
        ("F322W2", "sparta_994883815b", "crds_0060"),
        ("F444W", "sparta_994883815b", "crds_0059"),
        ("F322W2", "sparta_207d2a24b7", "crds_0176"),
        ("F444W", "sparta_207d2a24b7", "crds_0190"),
        ("F322W2", "sparta_207d2a24b7", "crds_0132"),
        ("F444W", "sparta_207d2a24b7", "crds_0136"),
    ):
        lo, hi = BAND[filt]
        x = np.arange(lo, hi, dtype=np.float64)
        d = (solution(filt, old, x) - solution(filt, new, x)) * NM
        print(f"   {filt} {old} minus {new}: {d.min():+.2f} to {d.max():+.2f} nm (rms {np.sqrt(np.mean(d**2)):.2f})")
    print()


def coverage() -> None:
    """Which map can hold each reference's outermost bins: Eureka! bins the columns whose wavelength is inside."""
    print("4. Columns 0-2047 inside the outermost bins of each reference, by map (0: that map cannot fill the bin)")
    x = np.arange(NCOL, dtype=np.float64)
    for target, rel, _, _ in REFS:
        filt = target.split("_")[1]
        t = pd.read_csv(PAPER / "records/published_spectra/pass_bar_references" / rel, index_col=0)
        for which in (0, len(t) - 1):
            a, b = t["wave_low"].iloc[which], t["wave_hig"].iloc[which]
            counts = []
            for n in ["eureka"] + [m for m, _ in candidates(filt)]:
                w = solution(filt, n, x)
                counts.append(f"{n.split('_')[-1][:7]} {int(np.sum((w >= a) & (w < b)))}")
            print(f"   {target:17s} bin {a:.4f}-{b:.4f}: " + ", ".join(counts))
    print()


def our_map() -> None:
    """Our Stage 3 wave_1d against the polynomial, and the ERS record's (the WASP-39b control)."""
    print("0. Which map our spectra and the WASP-39b record are on: wave_1d minus the polynomial at the same column")
    for filt, pattern in OUR_S3.items():
        files = sorted((PAPER / "data/inhouse_reductions").glob(pattern))
        if not files:
            raise SystemExit(f"no Stage 3 spectra match {pattern}")
        for f in files:
            with h5py.File(f, "r") as h:
                x, w = h["x"][()].astype(np.float64), h["wave_1d"][()]
            print(
                f"   ours {filt} {f.name}: columns {int(x[0])}-{int(x[-1])}, "
                f"largest |difference| {np.max(np.abs(w - eureka(filt, x))) * NM:.2e} nm"
            )
    with zipfile.ZipFile(PAPER / ERS_ZIP) as z, h5py.File(io.BytesIO(z.read(ERS_MEMBER)), "r") as h:
        x, w = h["x"][()].astype(np.float64), h["wave_1d"][()]
    print(
        f"   ERS record (Zenodo 10161743, {ERS_MEMBER.split('/')[-1]}, float32): columns {int(x[0])}-{int(x[-1])}, "
        f"largest |difference| {np.max(np.abs(w - eureka('F322W2', x))) * NM:.2e} nm\n"
    )


def shift_of(filt: str, name: str, wave: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Fractional column of each published wavelength on map `name`, and our wavelength there minus it (nm)."""
    col = column_of(filt, name, wave)
    return col, (eureka(filt, col) - wave) * NM


def shared_columns(filt: str, name: str, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """Per bin: columns binned both by the reference (edges on its map) and by us (same edges on ours).

    As a fraction of the reference's columns. Below 1, the two stop sharing photon noise.
    """
    x = np.arange(NCOL, dtype=np.float64)
    theirs, ours = solution(filt, name, x), eureka(filt, x)
    out = []
    for a, b in zip(lo, hi, strict=True):
        t = (theirs >= a) & (theirs < b)
        out.append(np.sum(t & (ours >= a) & (ours < b)) / max(int(np.sum(t)), 1))
    return np.array(out)


def measure(out_csv: Path) -> None:
    """Shift and depth change of each reference on the map it was binned on."""
    our_map()
    known_answer()
    by_column()
    statement_check()
    coverage()
    print("5. Each reference: the map it was binned on, the shift of its bins (our wavelength at the same column minus")
    print("   the published one), the depth change a shift that size gives on the spectrum's own slope (central")
    print("   difference of the published depths, so noise inflates it: an upper estimate), and the share of each")
    print("   reference bin's columns that our bin with the same edges also holds")
    rows = []
    for target, rel, name, source in REFS:
        filt = target.split("_")[1]
        t = pd.read_csv(PAPER / "records/published_spectra/pass_bar_references" / rel, index_col=0)
        wave = t["wave"].to_numpy()
        depth = t["rp/rs"].to_numpy() ** 2 * PPM
        err = 2 * t["rp/rs"].to_numpy() * 0.5 * (t["rp/rs_err_low"].to_numpy() + t["rp/rs_err_hih"].to_numpy()) * PPM
        width = (t["wave_hig"] - t["wave_low"]).to_numpy() * NM
        slope = np.gradient(depth, wave * NM)  # ppm per nm
        print(f"   {target} ({rel}): map {name}; {source}")
        maps = [("", name)] + ([("bound if the transfer fails, ", BOUND[target])] if target in BOUND else [])
        for prefix, used in maps:
            col, shift = shift_of(filt, used, wave)
            ddepth = slope * shift
            share = shared_columns(filt, used, t["wave_low"].to_numpy(), t["wave_hig"].to_numpy())
            print(
                f"      {prefix}{used}: {len(t)} bins of {np.median(width):.1f} nm; "
                f"shift {np.nanmin(shift):+.2f} to {np.nanmax(shift):+.2f} nm "
                f"({np.nanmax(np.abs(shift / width)):.2f} bin widths at most); depth change at most "
                f"{np.nanmax(np.abs(ddepth)):.0f} ppm = {np.nanmax(np.abs(ddepth / err)):.2f} sigma, median "
                f"{np.nanmedian(np.abs(ddepth / err)):.2f} sigma (median depth error {np.median(err):.0f} ppm); "
                f"shared columns {share.min():.2f}-{share.max():.2f}, median {np.median(share):.2f}"
            )
            if np.nanmax(np.abs(shift)) > 0:
                k = int(np.nanargmax(np.abs(ddepth)))
                print(f"         largest at {wave[k]:.4f} um: slope {slope[k]:+.2f} ppm/nm, shift {shift[k]:+.2f} nm")
            if prefix:
                continue
            for i in range(len(t)):
                rows.append(
                    {
                        "target": target,
                        "reference": rel,
                        "map": name,
                        "wave_um": wave[i],
                        "width_nm": width[i],
                        "column": col[i],
                        "shift_nm": shift[i],
                        "shared_columns": share[i],
                        "slope_ppm_per_nm": slope[i],
                        "depth_change_ppm": ddepth[i],
                        "depth_err_ppm": err[i],
                    }
                )
    pd.DataFrame(rows).to_csv(out_csv, index=False, float_format="%.6g")
    print(f"\n   per-bin table: {out_csv.name}")


def pin(out_dir: Path) -> None:
    """Move each reference binned on another map onto ours, keeping its columns; depths and errors unchanged."""
    x = np.arange(NCOL, dtype=np.float64)
    for target, rel, name, source in REFS:
        if name == "eureka":
            continue
        filt = target.split("_")[1]
        src = PAPER / "records/published_spectra/pass_bar_references" / rel
        t = pd.read_csv(src, index_col=0)
        lo, hi = t["wave_low"].to_numpy(), t["wave_hig"].to_numpy()
        new_lo = np.round(eureka(filt, column_of(filt, name, lo)), BIN_EDGE_DECIMALS)
        new_hi = np.round(eureka(filt, column_of(filt, name, hi)), BIN_EDGE_DECIMALS)
        if not (np.all(np.isfinite(new_lo)) and np.all(np.isfinite(new_hi))):
            raise SystemExit(f"{rel}: an edge lies off the detector on map {name}")
        theirs, ours = solution(filt, name, x), eureka(filt, x)
        print(f"{target}: {rel} on map {name} ({source})")
        for a, b, c, d in zip(lo, hi, new_lo, new_hi, strict=True):
            rec = x[(theirs >= a) & (theirs < b)]
            our = x[(ours >= c) & (ours < d)]
            if not np.array_equal(rec, our):
                raise SystemExit(f"bin {a:.4f}-{b:.4f} um: columns {rec} on {name}, {our} on ours")
            span = f"columns {int(rec[0])}-{int(rec[-1])}" if rec.size else "no column"
            print(f"   {a:.4f}-{b:.4f} um -> {c:.6f}-{d:.6f} um, {rec.size:2d} columns ({span})")
        out = out_dir / f"{Path(rel).stem}_pinned.csv"
        t["wave_low"], t["wave_hig"] = new_lo, new_hi
        t["wave"] = 0.5 * (new_lo + new_hi)
        t.to_csv(out, float_format="%.10g")
        print(f"   {len(t)} bins keep their columns on our map -> {out.name}\n")


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in ("measure", "pin"):
        raise SystemExit(__doc__)
    PAPER = Path(sys.argv[2])
    if sys.argv[1] == "measure":
        measure(Path(sys.argv[3]))
    else:
        pin(Path(sys.argv[3]))
