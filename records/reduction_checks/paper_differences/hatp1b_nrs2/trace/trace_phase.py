"""HAT-P-1b NRS2: is the published (Eureka! column) minus ours residual set by the sub-pixel trace phase?

Phase per column = flux-weighted centroid of the production median frame (straightened by integer column shifts, so
the sub-pixel phase is kept) over rows peak-2..peak+2, minus the aperture centre row. Integer straightening makes the
phase jump by ~1 px at each row crossing of the true trace. Tests on the published bins: regression of the residual on
the bin-mean phase and on |phase|, significance by circular-shift permutation of the regressor (keeps the residual's
autocorrelation), and the residual step across every crossing against the step across the same number of random
places. No rerun.
"""
import os
import sys

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
OUT = f"{P}/scratch/overnight/hp1b_nrs2/trace"
f = h5py.File(f"{P}/data/inhouse_reductions/HAT-P-1b/nrs2/Stage3/S3_2026-12-18_hatp1b_nrs2_run1/ap4_bg8/S3_hatp1b_nrs2_ap4_bg8_SpecData.h5")
m, w = f["medflux"][:], f["wave_1d"][:].astype(float)
src = 13  # index of the aperture centre row in the straightened frame (log: 'src_ypos ... row 13', y[13] = 14)
rows = np.arange(m.shape[0])[:, None]
win = np.abs(rows - src) <= 2
mm = np.where(win, np.clip(m, 0, None), 0)
phase = (mm * rows).sum(0) / mm.sum(0) - src
good = np.isfinite(phase) & (mm.sum(0) > 0)
# crossings: phase jumps by more than 0.5 between neighbouring columns
jump = np.where(good[1:] & good[:-1] & (np.abs(np.diff(phase)) > 0.5))[0]
crossings_um = w[jump]

wv, dp, ep = fl.reference("NRS2", "EurTD")
o = pd.read_csv(f"{P}/scratch/overnight/hp1b_nrs2/wshift/wshift_depths.csv")
o.columns = ["delta", "wave", "d", "e"]
o = o[o.delta == 0]
assert np.allclose(o.wave.to_numpy(), wv, atol=1e-5)
r = dp - o.d.to_numpy()
z = pd.read_csv(f"{P}/records/published_spectra/pass_bar_references/HAT-P-1b/G395H_NRS2_Ashtari.csv")
lo, hi = z.wave_low.to_numpy(), z.wave_hig.to_numpy()
bph, babs, bspread = (np.full(len(wv), np.nan) for _ in range(3))
for i in range(len(wv)):
    s = good & (w >= lo[i]) & (w < hi[i])
    bph[i], babs[i] = phase[s].mean(), np.abs(phase[s]).mean()
    bspread[i] = phase[s].max() - phase[s].min()
ok = np.isfinite(r) & np.isfinite(bph)
rng = np.random.default_rng(20261222)
lines = [f"columns {good.sum()}, phase range {np.nanmin(phase):+.2f}..{np.nanmax(phase):+.2f}",
         f"row crossings at (um): {', '.join(f'{c:.3f}' for c in crossings_um)}",
         f"published bins {ok.sum()}; residual EurTD-ours: mean {r[ok].mean():+.1f}, rms {r[ok].std():.1f} ppm"]


def slope(xv, yv):
    A = np.vstack([xv, np.ones_like(xv)]).T
    c, res, *_ = np.linalg.lstsq(A, yv, rcond=None)
    sig = np.sqrt(np.sum((yv - A @ c) ** 2) / (len(yv) - 2))
    return c[0], sig * np.sqrt(np.linalg.inv(A.T @ A)[0, 0]), np.corrcoef(xv, yv)[0, 1]


for name, reg in (("mean phase", bph), ("mean |phase|", babs)):
    b, eb, c = slope(reg[ok], r[ok])
    null = np.array([np.corrcoef(np.roll(reg[ok], k), r[ok])[0, 1] for k in range(3, ok.sum() - 3)])
    p = np.mean(np.abs(null) >= abs(c))
    lines.append(f"residual vs {name}: slope {b:+.1f} +- {eb:.1f} ppm/px, corr {c:+.3f}, circular-shift p {p:.3f} (n {len(null)})")

# residual step across each crossing: mean of the 3 bins after minus 3 bins before
idx = np.searchsorted(wv, crossings_um)


def cross_step(k):
    a, b = r[max(k - 3, 0):k], r[k:k + 3]
    return np.nanmean(b) - np.nanmean(a)


steps = [(c, cross_step(k), np.sign(phase[j + 1] - phase[j])) for c, k, j in zip(crossings_um, idx, jump) if 3 <= k <= len(wv) - 3]
for c, s, sg in steps:
    lines.append(f"  crossing {c:.3f} um (phase jump sign {sg:+.0f}): residual step {s:+.1f} ppm")
allk = np.arange(3, len(wv) - 2)
rand = np.array([cross_step(k) for k in allk])
ss = np.array([s * sg for _, s, sg in steps])
lines.append(f"signed mean step at crossings {ss.mean():+.1f} ppm (n {len(ss)}); rms of the 3-bin step at all positions {np.nanstd(rand):.1f}; "
             f"mean over n random positions has sd {np.nanstd(rand) / np.sqrt(max(len(ss), 1)):.1f}")
pd.DataFrame({"wave": wv, "resid": r, "phase": bph, "absphase": babs, "spread": bspread}).to_csv(f"{OUT}/bins.csv.tmp", index=False)
os.replace(f"{OUT}/bins.csv.tmp", f"{OUT}/bins.csv")
pd.DataFrame({"wave": w, "phase": phase}).to_csv(f"{OUT}/columns.csv.tmp", index=False)
os.replace(f"{OUT}/columns.csv.tmp", f"{OUT}/columns.csv")
with open(f"{OUT}/trace_phase.log.tmp", "w") as fh:
    fh.write("\n".join(lines) + "\n")
os.replace(f"{OUT}/trace_phase.log.tmp", f"{OUT}/trace_phase.log")
print("\n".join(lines))
