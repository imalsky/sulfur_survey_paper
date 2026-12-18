"""WASP-166b red excess: column mask, Stage 4 clip and per-column normalisation on the driver's own Stage 3.

usage: mask_variants.py S3_SPECDATA S4_LCDATA S4_ECF OUT_CSV NPROC
Each publication bin is rebuilt from optspec and fitted as in extract_test.py (published orbit, model limb
darkening fixed, least squares). Variants:
  ours     the driver's 54 masked columns, 5-sigma clip (the base)
  pub      the 10 columns Mayo et al. 2025 mask (their S4 control file), 5-sigma clip
  nomask   no column masked
  clip3    the driver's mask, 3-sigma clip (their S4 setting)
  colnorm  the driver's mask, each column divided by its own median before the bin mean (a flat or
           throughput error per column cancels in a normalised light curve; this checks it does)
"""

import multiprocessing
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from extract_test import BANDS, clip  # noqa: E402
from offset_ladder import PPM, PUBLISHED_ORBIT, fit  # noqa: E402

PUB_MASK = {1084, 1085, 1094, 1095, 1096, 1097, 1098, 1239, 1586, 1587}  # their S4_wasp166b.ecf mask_columns


def one(args):
    """Fit one chunk of light curves with the published orbit; return depths in ppm."""
    time, series, ld, decor = args
    res = []
    for f, nsig in series:
        f = clip(f / np.nanmedian(f), nsig=nsig)
        err = np.full_like(f, np.nanstd(np.diff(f)) / np.sqrt(2))
        sol, _ = fit(time, f, err, PUBLISHED_ORBIT, ld, decor)
        res.append(sol.x[0] ** 2 * PPM)
    return res


def main():
    """Run the check; arguments: Stage 3 file, Stage 4 file, control file, output CSV, processes."""
    s3, s4, ecf, out, nproc = sys.argv[1:6]
    ours = set(int(v) for v in re.search(r"^mask_columns\s+\[([^\]]*)\]", open(ecf).read(), re.M).group(1).split(","))
    with xr.open_dataset(s3, engine="h5netcdf") as d:
        time = d["time"].to_numpy()
        wave = d["wave_1d"].to_numpy()
        x = d["x"].to_numpy()
        opt = d["optspec"].to_numpy().astype(float)
        decor = [d[k].to_numpy() - np.nanmean(d[k].to_numpy()) for k in ("centroid_y", "centroid_sy")]
    with xr.open_dataset(s4, engine="h5netcdf") as d:
        lo, hi = d["wave_low"].to_numpy(), d["wave_hi"].to_numpy()
        ld = d["exotic-ld_quad"].to_numpy()
    norm = opt / np.nanmedian(opt, axis=0, keepdims=True)
    jobs, rows = [], []
    for k, (a, b) in enumerate(zip(lo, hi)):
        inbin = (wave >= a) & (wave < b)
        c_ours = np.flatnonzero(inbin & ~np.isin(x, list(ours)))
        c_pub = np.flatnonzero(inbin & ~np.isin(x, list(PUB_MASK)))
        c_all = np.flatnonzero(inbin)
        if len(c_ours) == 0:
            continue
        rows.append([a, b, len(c_all) - len(c_ours), len(c_all) - len(c_pub)])
        series = [
            (opt[:, c_ours].sum(1), 5.0),
            (opt[:, c_pub].sum(1), 5.0),
            (opt[:, c_all].sum(1), 5.0),
            (opt[:, c_ours].sum(1), 3.0),
            (norm[:, c_ours].mean(1), 5.0),
        ]
        jobs.append((time, series, tuple(ld[k]), decor))
    with multiprocessing.Pool(int(nproc)) as pool:
        fitted = pool.map(one, jobs, chunksize=1)
    names = ["ours", "pub", "nomask", "clip3", "colnorm"]
    t = pd.DataFrame([r + f for r, f in zip(rows, fitted)], columns=["wave_low", "wave_hig", "n_ours", "n_pub"] + names)
    t.to_csv(out, index=False, float_format="%.6g")
    w = 0.5 * (t.wave_low + t.wave_hig)
    print("variant minus ours (ppm), mean +- error of the mean over bins")
    print("band       " + "".join(f"{v:>18s}" for v in names[1:]))
    for a, b in BANDS + [(2.8, 4.6)]:
        m = (w >= a) & (w < b)
        cells = [
            f"{(t[v] - t.ours)[m].mean():+8.2f} +- {(t[v] - t.ours)[m].std() / np.sqrt(m.sum()):5.2f}"
            for v in names[1:]
        ]
        print(f"{a:.1f}-{b:.1f}  " + "".join(f"{c:>18s}" for c in cells) + f"  (n={m.sum()})")
    m = t.n_ours != t.n_pub
    print(f"bins where the masks differ: {m.sum()}; pub - ours there: mean {(t.pub - t.ours)[m].mean():+.1f} ppm")
    print(t.loc[np.abs(t.pub - t.ours) > 10, ["wave_low", "n_ours", "n_pub", "ours", "pub"]].to_string())


if __name__ == "__main__":
    main()
