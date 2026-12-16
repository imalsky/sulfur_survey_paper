"""Compare Stage 3 spectra made with and without the two Stage 3 repairs, column by column.

usage: repair_grid.py GRID_DIR TARGET DET [COLUMN ...]
GRID_DIR holds one folder per variant (A = Eureka! 1.4 as shipped, B5 = clip repair with 5 passes on the shipped
gain cut, C = gain cut repaired, D1 and D5 = both, with 1 or 5 clip passes), all from the same Stage 2 files.
"""

import glob
import sys

import h5py
import numpy as np

VARIANTS = ("A", "B5", "C", "D1", "D5")
MAD_TO_SIGMA = 1.4826
NOISY = 1.05  # a column is called noisier or quieter when its scatter changes by more than 5 %
SHIFTED = 2.0  # a depth is called shifted when it moves by more than 2 of its own errors

grid, target, det = sys.argv[1:4]
watch = [int(c) for c in sys.argv[4:]]


def load(name):
    """Read the spectra, masks and median frame of one variant's Stage 3 file."""
    hits = glob.glob(f"{grid}/{name}/data/inhouse_reductions/{target}/{det}/Stage3/S3_*/ap*/*SpecData.h5")
    if len(hits) != 1:
        raise SystemExit(f"{name}: expected one SpecData file, found {len(hits)}")
    with h5py.File(hits[0]) as f:
        return {k: f[k][:] for k in ("optspec", "stdspec", "optmask", "medflux", "wave_1d")}


def columns(d, in_tr, out_tr):
    """Per column: scatter, depth, depth error, optimal-to-box flux ratio and whether the column is fully masked."""
    flux = np.where(d["optmask"].astype(bool), np.nan, d["optspec"].astype(float))
    norm = flux / np.nanmedian(flux[out_tr], axis=0)
    step = np.diff(norm[out_tr], axis=0)
    scatter = MAD_TO_SIGMA * np.nanmedian(np.abs(step - np.nanmedian(step, axis=0)), axis=0) / np.sqrt(2.0)
    depth = 1.0 - np.nanmedian(norm[in_tr], axis=0)
    # the error of a median is about 1.25 times that of a mean
    depth_err = 1.25 * scatter * np.sqrt(1.0 / in_tr.sum() + 1.0 / out_tr.sum())
    ratio = np.nanmedian(flux / d["stdspec"], axis=0)
    all_masked = np.all(np.isnan(flux), axis=0)
    return scatter, depth, depth_err, ratio, all_masked


runs = {name: load(name) for name in VARIANTS}
base = runs["A"]
white = np.nanmedian(base["stdspec"] / np.nanmedian(base["stdspec"], axis=0), axis=1)
white = np.array([np.nanmedian(white[max(0, i - 25) : i + 26]) for i in range(len(white))])
in_tr = white < 1.0 - 0.8 * (1.0 - white.min())
out_tr = white > 1.0 - 0.1 * (1.0 - white.min())
print(f"{target} {det}: {base['optspec'].shape[1]} columns, {in_tr.sum()} integrations in transit, {out_tr.sum()} out")
stats = {name: columns(d, in_tr, out_tr) for name, d in runs.items()}
s0, d0, e0, r0, m0 = stats["A"]
ok0 = np.isfinite(s0) & np.isfinite(d0)
print("variant  frame pixels changed  median scatter  noisier  quieter  depth shifted  fully masked  white scatter")
for name in VARIANTS:
    s, d, e, r, m = stats[name]
    ok = ok0 & np.isfinite(s) & np.isfinite(d)
    changed = int(np.sum(np.abs(runs[name]["medflux"] - base["medflux"]) > 1e-6 * np.abs(base["medflux"]) + 1e-9))
    flux = np.where(runs[name]["optmask"].astype(bool), np.nan, runs[name]["optspec"].astype(float))
    lc = np.nansum(flux[:, ok], axis=1)
    lc = lc / np.median(lc[out_tr])
    wstep = np.diff(lc[out_tr])
    wscat = MAD_TO_SIGMA * np.median(np.abs(wstep - np.median(wstep))) / np.sqrt(2.0)
    shift = np.abs(d - d0) / e0
    print(
        f"{name:7s}  {changed:19d}  {np.median(s[ok]) * 1e6:10.0f} ppm  {int(np.sum(s[ok] > NOISY * s0[ok])):7d}  "
        f"{int(np.sum(s[ok] < s0[ok] / NOISY)):7d}  {int(np.sum(shift[ok] > SHIFTED)):13d}  {int(m.sum()):12d}  "
        f"{wscat * 1e6:8.0f} ppm"
    )
for name in VARIANTS[1:]:
    s, d, e, r, m = stats[name]
    ok = ok0 & np.isfinite(s) & np.isfinite(d)
    shift = np.where(ok, (d - d0) / e0, 0.0)
    noise = np.where(ok, s / s0, 1.0)
    worst = sorted(set(np.argsort(-np.abs(shift))[:5]) | set(np.argsort(-noise)[:5]))
    print(
        f"{name}: columns with the largest depth shift or noise rise (column: depth shift in its errors, scatter ratio)"
    )
    print("   " + "  ".join(f"{c}: {shift[c]:+.1f}, {noise[c]:.2f}" for c in worst))
if watch:
    print("column  wavelength  " + "  ".join(f"{name + ' depth/scatter/opt:box':>26s}" for name in VARIANTS))
    for c in watch:
        cells = [f"{stats[n][1][c] * 1e6:8.0f} {stats[n][0][c] * 1e6:7.0f} {stats[n][3][c]:6.3f}" for n in VARIANTS]
        print(f"{c:6d}  {base['wave_1d'][c]:.4f} um  " + "  ".join(f"{cell:>26s}" for cell in cells))
