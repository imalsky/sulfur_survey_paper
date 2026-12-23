"""SOSS order 1 depths with the papers' masks (in use) and with one rule instead: mask only the zeroth orders that the frame search finds above half a bin error.

    mask.py NAME order1 OUT_DIR      (Eureka! Python; least squares on the Stage 3 column spectra, with the production orbit and limb darkening)

Columns the pipeline's own outlier test drops stay dropped; a column freed from a paper's mask is put through the same test (7 sigma, box 21).
"""
import ast, glob, pathlib, re, sys
import numpy as np, xarray as xr
T = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/fake_transits_nirspec_nircam_soss/tilt")
src = (T / "tilt.py").read_text(); exec(compile(src[: src.index("def lsq(")], "tilt", "exec"))
FOUND = {"WASP-39b_SOSS": [840, 1593], "WASP-96b_SOSS": [790], "HAT-P-12b_SOSS": [1584]}  # soss_field_stars/zero.log, at least 0.5 of an R = 100 bin error
HALF = 7  # columns each side: the 15 columns Radica et al. 2023 give a zeroth order
sp = xr.open_dataset(glob.glob(f"{P}{name}/{det}/Stage4_sci/*/*/*SpecData.h5")[0]); col = sp.x.values; f = sp.optspec.values.astype(float); m4 = sp.optmask.values.astype(bool); w1 = sp.wave_1d.values
ec = open(glob.glob(f"{P}{name}/{det}/Stage4_sci/*/*/*.ecf")[0]).read(); mc = re.search(r"^mask_columns\s+(\[.*?\])", ec, re.M); paper = np.isin(col, ast.literal_eval(mc.group(1)) if mc else [])
new = np.zeros(len(col), bool)
for c in FOUND.get(name, []): new |= abs(col - c) <= HALF
f = np.where(np.isfinite(f), f, np.nan); auto = np.all(m4, 0) & np.logical_not(paper)
nm = f / np.nanmedian(f, 0); mad = np.nanmedian(abs(np.diff(nm, axis=0)), 0); med = np.array([np.nanmedian(mad[max(0, i - 10) : i + 11]) for i in range(len(mad))]); dm = mad - med; bad7 = dm > 7 * 1.4826 * np.nanmedian(abs(dm - np.nanmedian(dm)))
auto |= paper & bad7
E = np.loadtxt(f"{P}{name}/{det}/bins_sci.txt"); res = []
def depth(cols, k):
    ff = np.where(m4[:, cols] & np.logical_not(paper[cols]), np.nan, f[:, cols]); r = np.nanmedian(ff[keep], 0); ok = np.isfinite(r) & (r > 0); ff, r = ff[:, ok], r[ok]; ff = np.where(np.isfinite(ff), ff, r * np.nanmean(ff / r, 1, keepdims=True)); y = ff.sum(1); g = keep & np.isfinite(y) & (y > 0); y = y / np.median(y[g]); A = np.stack([dip(k, 0), np.ones(n), x] + ramp, 1)
    for _ in range(3):
        b = np.linalg.lstsq(A[g], y[g], rcond=None)[0]; r = y - A @ b; g = g & (abs(r) < 5 * 1.4826 * np.median(abs(r[g])))
    return -b[0] * 1e6, np.sqrt(np.linalg.inv(A[g].T @ A[g])[0, 0]) * r[g].std(ddof=A.shape[1]) * 1e6
for k in range(nb):
    j = np.argmin(abs(E.mean(1) - wl[k])); q = (w1 >= E[j, 0]) & (w1 < E[j, 1]) & np.logical_not(auto); a, b = q & np.logical_not(paper), q & np.logical_not(new)
    if a.sum() < 2 or np.array_equal(a, b): continue
    d0, e0 = depth(np.flatnonzero(a), k); d1, e1 = depth(np.flatnonzero(b), k); res.append((k, E[j, 0], E[j, 1], d0, e0, d1, e1, a.sum(), b.sum()))
    print(f"MASK {name} {wl[k]:.3f} um: columns {a.sum()} -> {b.sum()}, depth {d1 - d0:+.0f} ppm = {(d1 - d0) / e0:+.2f} of its error, error x{e1 / e0:.2f}")
print(f"MASK {name}: paper masks {paper.sum()} columns, the search {new.sum()}; bins that change {len(res)}, pipeline outliers {auto.sum()}")
open(f"{out}/changes_{name}.csv", "w").write("group,wl_lo,wl_hi,dppm,escale\n" + "".join(f"NIRISS,{r[1]},{r[2]},{r[5] - r[3]:.2f},{r[6] / r[4]:.4f}\n" for r in res))
