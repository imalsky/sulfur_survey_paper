"""WASP-166b red excess: what an additive background error does to the driver's depths, from its own Stage 3.

usage: extract_test.py S3_SPECDATA S4_LCDATA S4_ECF OUT_CSV NPROC

From the saved Stage 3 spectra (optimal and box extraction, and the background level subtracted at the trace)
each publication bin of the S4 light curves is rebuilt over the same unmasked columns and fitted by least
squares with the published orbit, a line, the trace terms and the model limb darkening held fixed
(records/reduction_checks/baseline_w166/arm_depths.py). Variants:
  nobg     opt plus the whole background in the 9-row aperture (no Stage 3 background subtraction)
  opt      sum of optspec (reproduces the S4 light curve)
  std      sum of stdspec (box of 2*spec_hw+1 rows): a per-pixel background error d enters 9 d, against
           about d / sum(P^2) in opt, so std - opt measures d
  opt+10%  opt plus 10 % of the background in the 9-row aperture (a 10 % under-subtraction)
Also per bin: the background in the aperture over the stellar flux, and its in-transit change.
"""

import multiprocessing
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from offset_ladder import PPM, PUBLISHED_ORBIT, fit  # noqa: E402

SPEC_HW = 4
NAP = 2 * SPEC_HW + 1
BANDS = [(2.8, 3.4), (3.4, 4.0), (4.0, 4.6), (4.6, 5.2)]
T14_DAYS = 0.15  # half of it either side of mid-transit is in transit (WASP-166b T14 about 3.6 h)


def clip(f, box=5, nsig=5.0):
    """NaN points more than nsig robust sigmas from a running median of width box."""
    s = pd.Series(f).rolling(box, center=True, min_periods=1).median().to_numpy()
    r = f - s
    sig = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r)))
    out = f.copy()
    out[np.abs(r) > nsig * sig] = np.nan
    return out


def one(args):
    """Fit one chunk of light curves with the published orbit; return depth and error pairs in ppm."""
    time, series, ld, decor = args
    res = []
    for f in series:
        f = clip(f / np.nanmedian(f))
        err = np.full_like(f, np.nanstd(np.diff(f)) / np.sqrt(2))
        sol, _ = fit(time, f, err, PUBLISHED_ORBIT, ld, decor)
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * 2 * sol.cost / (sol.fun.size - sol.x.size)
        res += [sol.x[0] ** 2 * PPM, 2 * sol.x[0] * np.sqrt(cov[0, 0]) * PPM]
    return res


def main():
    """Run the check; arguments: Stage 3 file, Stage 4 file, control file, output CSV, processes."""
    s3, s4, ecf, out, nproc = sys.argv[1:6]
    txt = open(ecf).read()
    masked = set(int(v) for v in re.search(r"^mask_columns\s+\[([^\]]*)\]", txt, re.M).group(1).split(","))
    with xr.open_dataset(s3, engine="h5netcdf") as d:
        time = d["time"].to_numpy()
        wave = d["wave_1d"].to_numpy()
        x = d["x"].to_numpy()
        opt = d["optspec"].to_numpy().astype(float)
        std = d["stdspec"].to_numpy().astype(float)
        sky = d["skylev"].to_numpy().astype(float)
        omask = d["optmask"].to_numpy().astype(bool)
        decor = [d[k].to_numpy() - np.nanmean(d[k].to_numpy()) for k in ("centroid_y", "centroid_sy")]
    print(f"S3: {opt.shape}, optmask fraction {omask.mean():.2e}, columns {x.min()}-{x.max()}, masked {len(masked)}")
    with xr.open_dataset(s4, engine="h5netcdf") as d:
        lo, hi = d["wave_low"].to_numpy(), d["wave_hi"].to_numpy()
        ld = d["exotic-ld_quad"].to_numpy()
        lcd = np.where(d["mask"].to_numpy().astype(bool), np.nan, d["data"].to_numpy())
    intr = np.abs(time - PUBLISHED_ORBIT[2]) < T14_DAYS / 2 * 0.8
    oot = np.abs(time - PUBLISHED_ORBIT[2]) > T14_DAYS / 2 * 1.3
    jobs, rows = [], []
    for k, (a, b) in enumerate(zip(lo, hi)):
        cols = np.flatnonzero((wave >= a) & (wave < b) & ~np.isin(x, list(masked)))
        if len(cols) == 0:
            continue
        bad = omask[:, cols].any(axis=1)
        fo = np.where(bad, np.nan, opt[:, cols].sum(1))
        fs = np.where(bad, np.nan, std[:, cols].sum(1))
        bg = np.where(bad, np.nan, NAP * sky[:, cols].sum(1))
        frac = np.nanmedian(bg[oot]) / np.nanmedian(fo[oot])
        dsky = (np.nanmean(bg[intr]) - np.nanmean(bg[oot])) / np.nanmedian(fo[oot])
        rows.append([a, b, x[cols].min(), x[cols].max(), len(cols), bad.mean(), frac, dsky])
        jobs.append((time, [fo, fs, fo + 0.1 * bg, lcd[k], fo + bg], tuple(ld[k]), decor))
        sig = np.nanstd(np.diff(bg / np.nanmedian(fo))) / np.sqrt(2)
        rows[-1].append(sig * np.sqrt(1 / intr.sum() + 1 / oot.sum()))
    with multiprocessing.Pool(int(nproc)) as pool:
        fitted = pool.map(one, jobs, chunksize=1)
    cols = ["wave_low", "wave_hig", "col_min", "col_max", "ncols", "bad_frac", "bg_over_flux", "dbg_in_out", "dbg_err"]
    for v in ("opt", "std", "opt_bg10", "s4lc", "nobg"):
        cols += [f"{v}_ppm", f"{v}_err"]
    t = pd.DataFrame([r + f for r, f in zip(rows, fitted)], columns=cols)
    t.to_csv(out, index=False, float_format="%.6g")
    w = 0.5 * (t.wave_low + t.wave_hig)
    print("band        cols       bg/F(%)  dbg_in-out(ppm)  opt-s4lc  std-opt  (opt+10%bg)-opt  bin err")
    for a, b in BANDS + [(2.8, 5.2)]:
        m = (w >= a) & (w < b)
        q = t[m]
        print(
            f"{a:.1f}-{b:.1f}  {q.col_min.min():4d}-{q.col_max.max():4d}  {100 * q.bg_over_flux.median():7.3f}"
            f"  {PPM * q.dbg_in_out.mean():+7.2f} +- {PPM * np.sqrt((q.dbg_err**2).sum()) / m.sum():.2f}"
            f"  {(q.opt_ppm - q.s4lc_ppm).mean():+7.2f}"
            f"  {(q.std_ppm - q.opt_ppm).mean():+7.2f} +- {(q.std_ppm - q.opt_ppm).std() / np.sqrt(m.sum()):.2f}"
            f"  {(q.opt_bg10_ppm - q.opt_ppm).mean():+7.2f}"
            f"  nobg-opt {(q.nobg_ppm - q.opt_ppm).mean():+7.2f}"
            f" +- {(q.nobg_ppm - q.opt_ppm).std() / np.sqrt(m.sum()):.2f}"
            f"  {q.opt_err.median():6.1f}  (n={m.sum()})"
        )


if __name__ == "__main__":
    main()
