"""Least-squares depths of one set of WASP-166b light curves, for comparing reduction arms bin by bin.

usage: arm_depths.py LCDATA_H5 LD_LCDATA_H5 PUBLISHED_CSV OUT_CSV NPROC
Each channel of LCDATA_H5 that is a bin of the published table is fitted twice with the published orbit, a line
and the trace position and width terms: with the model limb darkening held fixed, and with both coefficients
free in 0-1 (rung 5 of offset_ladder.py). The model coefficients are read from LD_LCDATA_H5 (the driver's
publication-bin light curves) by bin edges, so every arm is fitted with the same coefficients. The fixed fit
is the one to compare arms with: it has no estimator shift (notes.md "WASP-166b offset ladder").
"""

import multiprocessing
import pathlib
import sys

import numpy as np
import pandas as pd
import xarray as xr
from offset_ladder import EDGE_TOL_UM, PPM, PUBLISHED_ORBIT, fit


def match(lo: np.ndarray, hi: np.ndarray, a: float, b: float) -> int | None:
    """Index of the bin with edges a, b in the arrays lo, hi, or None when no bin has them."""
    m = np.flatnonzero((np.abs(lo - a) < EDGE_TOL_UM) & (np.abs(hi - b) < EDGE_TOL_UM))
    if len(m) > 1:
        raise ValueError(f"bin {a}-{b} um matches {len(m)} bins")
    return int(m[0]) if len(m) else None


def depths(args) -> tuple[float, float, float, float]:
    """Depth and its error in ppm with fixed limb darkening, then with free limb darkening."""
    time, flux, err, ld, decor = args
    out = []
    for coefficients in (ld, None):
        sol, _ = fit(time, flux, err, PUBLISHED_ORBIT, coefficients, decor)
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * 2 * sol.cost / (sol.fun.size - sol.x.size)
        out += [sol.x[0] ** 2 * PPM, 2 * sol.x[0] * np.sqrt(cov[0, 0]) * PPM]
    return tuple(out)


def main() -> None:
    """Fit every channel that has a published bin and a model coefficient pair; write the table."""
    if len(sys.argv) != 6:
        raise SystemExit(__doc__)
    lc_file, ld_file, pub_file, out_file = (pathlib.Path(a) for a in sys.argv[1:5])
    with xr.open_dataset(lc_file, engine="h5netcdf") as ds:
        time = ds["time"].to_numpy()
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        err = ds["err"].to_numpy()
        decor = [ds[k].to_numpy() - np.nanmean(ds[k].to_numpy()) for k in ("centroid_y", "centroid_sy")]
        lo, hi = ds["wave_low"].to_numpy(), ds["wave_hi"].to_numpy()
    with xr.open_dataset(ld_file, engine="h5netcdf") as ds:
        ld_lo, ld_hi, ld = ds["wave_low"].to_numpy(), ds["wave_hi"].to_numpy(), ds["exotic-ld_quad"].to_numpy()
    pub = pd.read_csv(pub_file)
    pub_lo, pub_hi = pub["wave_low"].to_numpy(), pub["wave_hig"].to_numpy()
    scale = np.nanmedian(flux, axis=1, keepdims=True)
    flux, err = flux / scale, err / scale

    jobs, rows = [], []
    for k, (a, b) in enumerate(zip(lo, hi)):
        i, j = match(ld_lo, ld_hi, a, b), match(pub_lo, pub_hi, a, b)
        if i is None or j is None:
            continue
        rp = pub["rp/rs"][j]
        pub_err = rp * (pub["rp/rs_err_low"][j] + pub["rp/rs_err_hih"][j]) * PPM
        rows.append([a, b, int(np.isnan(flux[k]).sum()), rp**2 * PPM, pub_err])
        jobs.append((time, flux[k], err[k], tuple(ld[i]), decor))
    with multiprocessing.Pool(int(sys.argv[5])) as pool:
        fitted = pool.map(depths, jobs, chunksize=1)
    table = pd.DataFrame(
        [r + list(f) for r, f in zip(rows, fitted)],
        columns=[
            "wave_low",
            "wave_hig",
            "masked_points",
            "published_ppm",
            "published_err_ppm",
            "fixed_ppm",
            "fixed_err_ppm",
            "free_ppm",
            "free_err_ppm",
        ],
    )
    table.to_csv(out_file, index=False, float_format="%.6f")
    print(f"{lc_file}: {len(lo)} channels, {len(table)} with a published bin and model coefficients")


if __name__ == "__main__":
    main()
