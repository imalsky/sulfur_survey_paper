"""Per-column comparison of the Stage 3 spectra of the original run (jwst 2.0.1, pmap 1535) and the v10 rerun
(jwst 1.12.2, pmap 1253), around the bins that moved.

usage: diag_columns.py DET WAVE_UM
For every column of the bin holding WAVE_UM (and 3 columns either side): a depth proxy from the optimal spectrum
(baseline = linear fit to out-of-transit points, depth = 1 - mean in-transit flux / baseline over the full-transit
part), the masked fraction, and the median flux. Also the same proxy for the whole bin (sum of its columns).
"""

import glob
import sys

import h5py
import numpy as np

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions"
RUNS = {"orig": f"{R}/HAT-P-30b", "v10": f"{R}/HAT-P-30b_checks/test4/v10/HAT-P-30b"}
T0_BMJD = 60380.139377  # white-light mid-transit of the original NRS1 fit
FULL_HALF_D = 0.035  # inside second-third contact (total duration about 0.094 d)
OUT_HALF_D = 0.06  # outside first-fourth contact
PPM = 1e6


def load(run: str, det: str) -> dict:
    """Return the optimal spectrum, mask, time, wavelength and column arrays of the Stage 3 file of one run."""
    f = glob.glob(f"{RUNS[run]}/{det}/Stage3/S3_*/ap4_bg*/S3_*SpecData.h5")[0]
    with h5py.File(f, "r") as h:
        return {k: h[k][:] for k in ("optspec", "optmask", "time", "wave_1d", "x")}


def depth_proxy(flux: np.ndarray, t: np.ndarray, good: np.ndarray) -> float:
    """Return 1 minus the mean full-transit flux over a linear out-of-transit baseline (dimensionless)."""
    dt = t - T0_BMJD
    out = good & (np.abs(dt) > OUT_HALF_D)
    full = good & (np.abs(dt) < FULL_HALF_D)
    c = np.polyfit(dt[out], flux[out], 1)
    base = np.polyval(c, dt)
    return float(1 - np.mean(flux[full] / base[full]))


def main() -> None:
    """Print the per-column depth proxies of the two runs around the bin holding the wavelength given."""
    det, wave = sys.argv[1], float(sys.argv[2])
    lo, hi = np.loadtxt(f"{RUNS['orig']}/{det}/bins.txt").T
    b = int(np.where((lo <= wave) & (hi > wave))[0][0])
    d = {r: load(r, det) for r in RUNS}
    w = d["orig"]["wave_1d"]
    if np.abs(w - d["v10"]["wave_1d"]).max() > 1e-4:  # um
        raise ValueError("wavelength grids differ")
    t = d["orig"]["time"] - 0 if d["orig"]["time"].max() > 50000 else d["orig"]["time"] + 60380.0
    cols = np.where((w >= lo[b]) & (w < hi[b]))[0]
    print(f"{det} bin {b} [{lo[b]:.4f},{hi[b]:.4f}] um, columns {d['orig']['x'][cols[0]]}-{d['orig']['x'][cols[-1]]}")
    print("col  wave    depth_orig depth_v10 diff(ppm)  masked_orig masked_v10  medflux_orig medflux_v10")
    for i in range(cols[0] - 3, cols[-1] + 4):
        row = []
        for r in RUNS:
            f, m = d[r]["optspec"][:, i], d[r]["optmask"][:, i]
            good = (m == 0) & np.isfinite(f)
            row.append((depth_proxy(f, t, good) if good.sum() > 100 else np.nan, 1 - good.mean(), np.nanmedian(f)))
        flag = "*" if i in cols else " "
        print(
            f"{d['orig']['x'][i]:4d}{flag} {w[i]:.4f}  {row[0][0] * PPM:9.0f} {row[1][0] * PPM:9.0f} "
            f"{(row[0][0] - row[1][0]) * PPM:9.0f}"
            f"   {row[0][1]:.3f}      {row[1][1]:.3f}     {row[0][2]:10.1f} {row[1][2]:10.1f}"
        )
    for r in RUNS:
        f = np.where(d[r]["optmask"][:, cols] == 0, d[r]["optspec"][:, cols], np.nan)
        s = np.nansum(f, axis=1)
        print(
            r,
            "bin proxy depth (ppm)",
            round(depth_proxy(s, t, np.isfinite(s)) * PPM, 1),
            "masked pixels in bin",
            int((d[r]["optmask"][:, cols] != 0).sum()),
        )


if __name__ == "__main__":
    main()
