"""Which wavelength map a reduction was binned on, from a second reduction of the same visit whose map is known.

usage: cross_reduction_test.py PAPER_DIR > cross_reduction_test.log

Delta(lambda) is the pre-2023-08-24 CRDS map's shift against Eureka!'s polynomial at the same column (specwcs_0060
for F322W2, 0059 for F444W; nircam_wavelength.log section 2). A bin published at lambda covers polynomial-frame
wavelength lambda + a * Delta(lambda): a = 0 on the polynomial, a = 1 on the old CRDS map. The known reduction has
a fixed; the tested one's a is scanned. At each a the known spectrum is interpolated to the tested bins' positions,
a constant offset is fitted, and chi-square is computed with both errors in quadrature. The two reductions share
their photons, so those errors overstate the scatter between them: chi-square is rescaled to 1 per degree of freedom
at its minimum before chi-square at a = 0 and a = 1 are compared. Bins that leave the known spectrum at any a are
dropped for every a.
Pairs: WASP-107b Pegasus against the fiducial Eureka! reduction (Welbanks et al. 2024, Zenodo 10780449; Eureka!
S3 files set poly_wavelength True, a = 0), the pipeline GJ 3470b's reference comes from; HD 209458b Eureka! (the
pass-bar reference) against SPARTA (Xue et al. 2024, NASA Exoplanet Archive tables; SPARTA's map of 2023-02-01
equals specwcs_0060/0059 to 0.4 nm, a = 1). Both HD 209458b reductions also against a third one, the full-limb
spectrum of Maguire et al. (Zenodo 22896242; Eureka! 1.2.1, context jwst_1364: specwcs_0176/0190 or the
polynomial, both within 5 nm of the polynomial, so a = 0): SPARTA there is the calibration (a = 1 expected).
A second calibration with its map stated in the paper: HD 189733b Fu et al. 2024 analysis A ("the wavelength
solutions from the Flight Calibration Program 1076", the program the polynomial comes from; F322W2_Fu.csv,
F444W_Fu.csv) against Zhang et al. 2025 (SPARTA after its update, 1.5-3.6 nm from the polynomial, a = 0), a near 0
expected. Maguire's and Zhang's bins are 1.6 and 2.5 times the tested ones, so interpolation adds scatter.
Downloads are read: run with python -I.
"""

import sys
from pathlib import Path

import asdf
import numpy as np
import pandas as pd
from astropy.io import ascii as asc
from stdatamodels.jwst.transforms.models import NIRCAMForwardRowGrismDispersion

HERE = Path(__file__).resolve().parent
NCOL = 2048
XREF = {"F322W2": 1581.0, "F444W": 858.0}
YREF, TRACE_ROW = 35.0, 34.0
OLD = {"F322W2": "0060", "F444W": "0059"}
A_GRID = np.round(np.arange(-0.5, 1.5001, 0.05), 2)
PPM = 1e6
W107 = (
    "records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/FinalSpectra"
)
HD209 = "records/published_spectra/raw/HD209458b"
REFS = "records/published_spectra/pass_bar_references/HD189733b"
MAGUIRE = (
    "records/published_spectra/raw/zenodo_22896242_HD209458b_NIRCam/unpacked/Zenodo_upload/transmission spectra/"
    "HD209_JWST_NRC_EurHarm_MornEveSpec.txt"
)


def eureka(filt: str, x: np.ndarray) -> np.ndarray:
    """Eureka! 1.4's built-in map, um (as nircam_wavelength.py)."""
    if filt == "F322W2":
        xp = (x - 1571) / 1000
        return (
            3.9269369110332657 + 0.9811653393151226 * xp + 0.001666535535484272 * xp**2 - 0.002874123523765872 * xp**3
        )
    return 3.928041104137344 + 0.979649332832983 * (x - 852.0756) / 1000


def old_crds(filt: str, x: np.ndarray) -> np.ndarray:
    """The pre-2023-08-24 CRDS map at column x, um (as nircam_wavelength.py, no barycentric term)."""
    with asdf.open(HERE / "downloads" / "crds_specwcs" / f"jwst_nircam_specwcs_{OLD[filt]}.asdf") as af:
        t = af.tree
        m = NIRCAMForwardRowGrismDispersion(
            list(t["orders"]),
            lmodels=t["displ"],
            xmodels=t["dispx"],
            ymodels=t["dispy"],
            inv_lmodels=t.get("invdispl"),
            inv_xmodels=t.get("invdispx"),
            inv_ymodels=t.get("invdispy"),
        )
        n = x.size
        return np.asarray(m(x, np.full(n, TRACE_ROW), np.full(n, XREF[filt]), np.full(n, YREF), np.ones(n))[2])


def delta(filt: str, wave: np.ndarray) -> np.ndarray:
    """Polynomial wavelength at the column where the old CRDS map reads `wave`, minus `wave`, um."""
    x = np.arange(NCOL, dtype=np.float64)
    return eureka(filt, np.interp(wave, old_crds(filt, x), x)) - wave


def text_spectrum(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Centre (um), depth and error (ppm) of a 'wavelength bin_width depth error' table."""
    d = np.loadtxt(path)
    return d[:, 0], d[:, 2] * PPM, d[:, 3] * PPM


def archive_spectrum(path: Path, lo: float, hi: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Centre (um), depth and error (ppm) of an Archive table, centres in [lo, hi]."""
    t = asc.read(path, format="ipac")
    w = np.asarray(t["CENTRALWAVELNG"], dtype=np.float64)
    d = np.asarray(t["PL_TRANDEP"], dtype=np.float64) * 1e-2 * PPM
    e = (
        0.5
        * (
            np.abs(np.asarray(t["PL_TRANDEPERR1"], dtype=np.float64))
            + np.abs(np.asarray(t["PL_TRANDEPERR2"], dtype=np.float64))
        )
        * 1e-2
        * PPM
    )
    keep = (w >= lo) & (w <= hi)
    return w[keep], d[keep], e[keep]


def maguire_spectrum(path: Path, filt: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Centre (um), depth and error (ppm) of the full-limb spectrum of one filter.

    F322W2 rows come first; F444W rows start where the centre drops.
    """
    d = np.loadtxt(path)
    start = int(np.flatnonzero(np.diff(d[:, 0]) < 0)[0]) + 1
    rows = d[:start] if filt == "F322W2" else d[start:]
    return rows[:, 0], rows[:, 2] * 1e-2 * PPM, rows[:, 3] * 1e-2 * PPM


def reference_spectrum(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Centre (um), depth and error (ppm) of a pass-bar reference CSV."""
    t = pd.read_csv(path, index_col=0)
    rp = t["rp/rs"].to_numpy()
    err = rp * (t["rp/rs_err_low"].to_numpy() + t["rp/rs_err_hih"].to_numpy())  # 2 rp * mean rp error
    return t["wave"].to_numpy(), rp**2 * PPM, err * PPM


def scan(label: str, filt: str, known: tuple, a_known: float, tested: tuple) -> None:
    """Print chi-square against a for the tested reduction."""
    wk, dk, ek = known
    wt, dt, et = tested
    pk = wk + a_known * delta(filt, wk)  # positions of the known bins in the polynomial frame
    dlt = delta(filt, wt)
    lo, hi = pk.min(), pk.max()
    keep = np.ones(wt.size, dtype=bool)
    for a in A_GRID:
        p = wt + a * dlt
        keep &= (p >= lo) & (p <= hi)
    chi = []
    for a in A_GRID:
        p = (wt + a * dlt)[keep]
        model = np.interp(p, pk, dk)
        var = et[keep] ** 2 + np.interp(p, pk, ek) ** 2
        r = dt[keep] - model
        off = np.sum(r / var) / np.sum(1 / var)
        chi.append(np.sum((r - off) ** 2 / var))
    chi = np.array(chi)
    dof = int(keep.sum()) - 2
    scale = chi.min() / dof
    rs = chi / scale
    i0, i1 = int(np.argmin(np.abs(A_GRID))), int(np.argmin(np.abs(A_GRID - 1)))
    best = A_GRID[int(np.argmin(chi))]
    inside = A_GRID[rs <= rs.min() + 1]
    print(
        f"{label} ({filt}): {keep.sum()} of {wt.size} bins, shift on the old map {1e3 * dlt.min():+.1f} to "
        f"{1e3 * dlt.max():+.1f} nm"
    )
    print(
        f"   raw chi-square/dof at its minimum {scale:.3f}; best a = {best:+.2f} (1-sigma range {inside.min():+.2f} to "
        f"{inside.max():+.2f}); rescaled chi-square at a=0 minus at a=1: {rs[i0] - rs[i1]:+.1f}"
    )
    print("   a:      " + " ".join(f"{a:+5.2f}" for a in A_GRID[::4]))
    print("   chi2-min" + " ".join(f"{v - rs.min():6.1f}" for v in rs[::4]))


def main() -> None:
    """Run both pairs."""
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    paper = Path(sys.argv[1])
    w107 = paper / W107
    for filt in ("F322W2", "F444W"):
        scan(
            f"WASP-107b Pegasus against Eureka! (a = 0)",
            filt,
            text_spectrum(w107 / f"NIRCam_{filt}_Fiducial_Eureka_Spectrum.txt"),
            0.0,
            text_spectrum(w107 / "Pegasus_NIRCamSpectra" / f"NIRCam_{filt}_Pegasus_Spectrum.txt"),
        )
        scan(
            f"WASP-107b tshirt against Eureka! (a = 0)",
            filt,
            text_spectrum(w107 / f"NIRCam_{filt}_Fiducial_Eureka_Spectrum.txt"),
            0.0,
            text_spectrum(w107 / "tshirt_NIRCamSpectra" / f"NIRCam_{filt}_tshirt_Spectrum.txt"),
        )
    hd = paper / HD209
    for filt, lo, hi in (("F322W2", 2.3, 3.85), ("F444W", 3.99, 5.1)):
        scan(
            "HD 209458b Eureka! against SPARTA (a = 1)",
            filt,
            archive_spectrum(hd / "HD_209458_b_3.11218_5413_51.tbl", lo, hi),
            1.0,
            archive_spectrum(hd / "HD_209458_b_3.11218_5413_50.tbl", lo, hi),
        )
    mag = paper / MAGUIRE
    for filt, lo, hi in (("F322W2", 2.3, 3.85), ("F444W", 3.99, 5.1)):
        scan(
            "Calibration: HD 209458b SPARTA (Xue et al. 2024, map of 2023-02-01, expected a = 1) "
            "against Maguire et al. (a = 0)",
            filt,
            maguire_spectrum(mag, filt),
            0.0,
            archive_spectrum(hd / "HD_209458_b_3.11218_5413_51.tbl", lo, hi),
        )
        scan(
            "HD 209458b Eureka! (Xue et al. 2024, the pass-bar reference) against Maguire et al. (a = 0)",
            filt,
            maguire_spectrum(mag, filt),
            0.0,
            archive_spectrum(hd / "HD_209458_b_3.11218_5413_50.tbl", lo, hi),
        )
    refs = paper / REFS
    for filt in ("F322W2", "F444W"):
        scan(
            "Calibration: HD 189733b Fu et al. 2024 analysis A (the Program 1076 solutions, expected a near 0) "
            "against Zhang et al. 2025 (a = 0)",
            filt,
            reference_spectrum(refs / f"{filt}_Zhang.csv"),
            0.0,
            reference_spectrum(refs / f"{filt}_Fu.csv"),
        )


if __name__ == "__main__":
    main()
