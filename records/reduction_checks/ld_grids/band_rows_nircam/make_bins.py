"""Write the bins files, published depth errors and orbit files of the NIRCam limb-darkening known-answer test.

usage: make_bins.py OUT_DIR PARAMS_CSV ERS_R100_CSV ZHANG_TBL FU_TXT XUE_TBL W80_F322W2_DAT W80_F444W_DAT

Science grids (the draft NIRCam recipe: F322W2 2.45-3.95 um, F444W 3.89-5.045 um, R = 100):
  "sci": the driver's `R100:lo:hi` construction (reduce.py `bin_edges`: edge ratio 201/199, floored count);
  "geo": records/reduction_checks/ld_grids/survey_setup.py `segments` (geomspace, rounded count, exact ends).
Published grids, one file per filter (the band of a bin runs to the next lower edge, so filters are never mixed):
  WASP-39b F322W2: ERS record R100.csv (Carter et al. 2024), wave_low/wave_hig;
  HD 189733b: Zhang et al. 2025 archive table (full widths), split at the repeated 3.925 um row ("pub");
  HD 189733b: Fu et al. 2024 Zenodo 11459715 spectrum (half widths), split where the centres restart ("fu");
  HD 209458b: Xue et al. 2024 archive table, Eureka! (full widths); F322W2 takes the bins ending at or below
  4.00 um, F444W those starting at or above 3.88 um, so the 0.02 um overlap bins are in both;
  WASP-80b: Zenodo 25105532 Bell_WASP80b_*_dl015 spectra (half widths).
Each bins file has a companion `<name>_sigma.txt` (lower edge, upper edge, depth error in ppm): published errors for
the published grids; for the science grids an estimate, the reference spectrum's error times
sqrt(published width / science width), interpolated at the bin centre. Orbits: PARAMS_CSV (reduction_params.csv).
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PPM = 1e6
CONSTANT_R_RATIO = 201.0 / 199.0  # code/reduction_pipeline/reduce.py
RANGES = {"f322w2": (2.45, 3.95), "f444w": (3.89, 5.045)}  # notes.md, draft NIRCam recipe
F322W2_TOP_UM = 4.00  # Xue et al. 2024: F322W2 bins end at or below this
F444W_BOTTOM_UM = 3.88  # Xue et al. 2024: F444W bins start at or above this
HOSTS = {  # survey name: (reduction_params.csv name, filters)
    "WASP-39b": ("WASP-39 b", ("f322w2",)),
    "HD189733b": ("HD 189733 b", ("f322w2", "f444w")),
    "HD209458b": ("HD 209458 b", ("f322w2", "f444w")),
    "WASP-80b": ("WASP-80 b", ("f322w2", "f444w")),
}


def driver_r100(lo: float, hi: float) -> np.ndarray:
    """Return the edges reduce.py `bin_edges` makes from 'R100:lo:hi'."""
    n = int(np.floor(np.log(hi / lo) / np.log(CONSTANT_R_RATIO)))
    return lo * CONSTANT_R_RATIO ** np.arange(n + 1)


def geo_r100(lo: float, hi: float) -> np.ndarray:
    """Return the edges survey_setup.py `segments` makes."""
    return np.geomspace(lo, hi, round(np.log(hi / lo) * 100.0) + 1)


def archive_table(path: str) -> np.ndarray:
    """Return centre, width, depth (percent), err1, err2 rows of a NASA Exoplanet Archive spectra table."""
    with Path(path).open() as f:
        rows = [ln.split()[:5] for ln in f if ln.strip() and ln.strip()[0].isdigit()]
    return np.array(rows, dtype=float)


def write(out: Path, name: str, lo: np.ndarray, hi: np.ndarray, sigma: np.ndarray) -> None:
    """Write one bins file and its error file."""
    np.savetxt(out / "bins" / f"{name}.txt", np.column_stack([lo, hi]), fmt="%.6f")
    np.savetxt(out / "bins" / f"{name}_sigma.txt", np.column_stack([lo, hi, sigma]), fmt="%.6f %.6f %.2f")


def published(argv: list[str]) -> dict[tuple[str, str, str], tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Return (lower edges, upper edges, depth errors in ppm) of every published grid."""
    ers, zhang, fu, xue, w80a, w80b = argv
    pub = {}
    t = pd.read_csv(ers)
    rp = t["rp/rs"].to_numpy()
    err = 0.5 * (t["rp/rs_err_low"].to_numpy() + t["rp/rs_err_hih"].to_numpy())
    pub["WASP-39b", "f322w2", "pub"] = (t["wave_low"].to_numpy(), t["wave_hig"].to_numpy(), 2 * rp * err * PPM)
    z = archive_table(zhang)
    split = int(np.flatnonzero(np.diff(z[:, 0]) <= 0)[0]) + 1
    zerr = 0.5 * (z[:, 3] + np.abs(z[:, 4])) * 1e4
    for f, sl in (("f322w2", slice(0, split)), ("f444w", slice(split, None))):
        pub["HD189733b", f, "pub"] = (z[sl, 0] - 0.5 * z[sl, 1], z[sl, 0] + 0.5 * z[sl, 1], zerr[sl])
    g = np.loadtxt(fu)
    split = int(np.flatnonzero(np.diff(g[:, 0]) <= 0)[0]) + 1
    for f, sl in (("f322w2", slice(0, split)), ("f444w", slice(split, None))):
        pub["HD189733b", f, "fu"] = (g[sl, 0] - g[sl, 1], g[sl, 0] + g[sl, 1], g[sl, 3] * PPM)
    x = archive_table(xue)
    xlo, xhi, xerr = x[:, 0] - 0.5 * x[:, 1], x[:, 0] + 0.5 * x[:, 1], 0.5 * (x[:, 3] + np.abs(x[:, 4])) * 1e4
    for f, m in (("f322w2", xhi <= F322W2_TOP_UM + 1e-9), ("f444w", xlo >= F444W_BOTTOM_UM - 1e-9)):
        pub["HD209458b", f, "pub"] = (xlo[m], xhi[m], xerr[m])
    for f, path in (("f322w2", w80a), ("f444w", w80b)):
        w = np.loadtxt(path)
        pub["WASP-80b", f, "pub"] = (w[:, 0] - w[:, 1], w[:, 0] + w[:, 1], w[:, 3] * PPM)
    return pub


def main() -> None:
    """Write every bins file, error file, orbit file and the case list."""
    out = Path(sys.argv[1])
    (out / "bins").mkdir(parents=True, exist_ok=True)
    (out / "orbits").mkdir(parents=True, exist_ok=True)
    params = pd.read_csv(sys.argv[2]).set_index("pl_name")
    pub = published(sys.argv[3:9])
    cases = []
    for host, (pname, filters) in HOSTS.items():
        r = params.loc[pname]
        orbit = {"rp": float(r.pl_ratror), "a_rs": float(r.pl_ratdor), "inc": float(r.pl_orbincl)}
        (out / "orbits" / f"{host}.json").write_text(
            json.dumps({"source": "reduction_params.csv", "detectors": dict.fromkeys(filters, orbit)}, indent=1)
        )
        star = f"{r.st_met} {r.st_teff:.0f} {r.st_logg} {r.pl_orbper}"
        for f in filters:
            plo, phi, perr = pub[host, f, "pub"]
            noise = perr * np.sqrt(phi - plo)  # error times sqrt(width): the reference's noise per sqrt(um)
            for grid, edges in (("sci", driver_r100(*RANGES[f])), ("geo", geo_r100(*RANGES[f]))):
                lo, hi = edges[:-1], edges[1:]
                sig = np.interp(0.5 * (lo + hi), 0.5 * (plo + phi), noise) / np.sqrt(hi - lo)
                write(out, f"{host}_{f}_{grid}", lo, hi, sig)
                cases.append(f"{host}_{f}_{grid} {host} {f} {star}")
            for grid in ("pub", "fu"):
                if (host, f, grid) in pub:
                    write(out, f"{host}_{f}_{grid}", *pub[host, f, grid])
                    cases.append(f"{host}_{f}_{grid} {host} {f} {star}")
    (out / "cases.txt").write_text("\n".join(cases) + "\n")


if __name__ == "__main__":
    main()
