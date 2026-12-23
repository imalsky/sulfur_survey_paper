"""NRS2 and NRS1 mean offsets among: published table (Eureka! column), published limb mean (Fig. A3), our
production spectroscopic depths, and the white depths (figure vs ours, same model). Flux-weighted means use our
per-bin Stage 4 flux. Shows which published product carries the white-light offset."""
import sys
import h5py
import numpy as np
import pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl
lm = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/r8/limb_fig.csv")
for det in ("nrs2", "nrs1"):
    p = fl.production(det); w, d, e = fl.reference(det.upper())
    with h5py.File(fl.lcfile(det)) as h:
        F = np.nanmedian(np.where(np.array(h["mask"]).astype(bool), np.nan, np.array(h["data"]))[:, :400], axis=1)
    lim = np.interp(p.wave, lm.wave, lm["mean"], left=np.nan, right=np.nan)
    near = np.array([np.min(np.abs(lm.wave - x)) < 0.006 for x in p.wave])
    lim[np.logical_not(near)] = np.nan
    ok = np.isfinite(lim)
    def mw(x, m):
        return np.nansum((x * F)[m]) / np.sum(F[m])
    o = p.d.values
    print(f"{det}: n={len(o)} (limb matched {ok.sum()})")
    print(f"  table - ours: mean {np.mean(d - o):+.1f}, flux-weighted {mw(d - o, np.isfinite(d)):+.1f}")
    print(f"  limb mean - ours: mean {np.nanmean(lim - o):+.1f}, flux-weighted {mw(lim - o, ok):+.1f}")
    print(f"  limb mean - table: mean {np.nanmean(lim - d):+.1f}")
    print(f"  ours flux-weighted spectroscopic depth {mw(o, np.isfinite(o)):.1f}; table {mw(d, np.isfinite(d)):.1f}")
