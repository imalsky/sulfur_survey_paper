"""HAT-P-1b NRS2 injection check: recovered depth of the injected flat transit, injected run minus control run.

Per channel, on the integrations FIT_LO..FIT_HI (all before the real ingress), least squares of flux on
[1, t - tmid, s(t)] with s the injected uniform-disk shape normalised to unit depth; depth = -coef_s / coef_1.
Paired: the same fit on the control run (same pipeline, raw data without injection) takes out the photon noise.
usage: inj_fit.py INJ_LCDATA CTRL_LCDATA
Writes inj_fit.csv and inj_fit.log beside this script.
"""
import json
import os
import sys

import batman
import numpy as np
import pandas as pd
import xarray as xr

HERE = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/inject"
meta = json.load(open(os.environ.get("INJ_META", f"{HERE}/uncal/inject.json")))
FIT_LO, FIT_HI = 10, 440


def load(fn):
    d = xr.open_dataset(fn)
    f = d.data.values.astype(float)
    f[d.mask.values.astype(bool)] = np.nan
    w = d.wavelength.values.astype(float)
    t = np.asarray(d.time.values, dtype=np.float64)
    d.close()
    return w, t, f


wi, ti, fi = load(sys.argv[1])
wc, tc, fc = load(sys.argv[2])
assert np.allclose(wi, wc) and np.allclose(ti, tc)
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = meta["t0_mjd"], meta["per"], meta["rp_inj"], meta["a"], 90.0, 0.0, 90.0
p.limb_dark, p.u = "uniform", []
s = (1 - batman.TransitModel(p, ti).light_curve(p)) / meta["rp_inj"] ** 2
sel = np.zeros(len(ti), bool)
sel[FIT_LO:FIT_HI] = True
tau = ti - ti[sel].mean()


def depth(f):
    out = np.full(f.shape[0], np.nan)
    for k in range(f.shape[0]):
        g = sel & np.isfinite(f[k])
        if g.sum() < 100:
            continue
        A = np.column_stack([np.ones(g.sum()), tau[g], s[g]])
        c, *_ = np.linalg.lstsq(A, f[k, g], rcond=None)
        out[k] = -c[2] / c[0] * 1e6
    return out


di, dc = depth(fi), depth(fc)
dd = di - dc
ok = np.isfinite(dd)
up = wi > 4.65
x = wi[ok] - wi[ok].mean()
cf, cov = np.polyfit(x, dd[ok], 1, cov=True)
lines = [f"injected depth {meta['depth_ppm']:.1f} ppm, integrations {meta['first_int']}-{meta['last_int']}, fit window {FIT_LO}-{FIT_HI}",
         f"channels {ok.sum()}; recovered (inj - ctrl): mean {dd[ok].mean():.2f}, median {np.median(dd[ok]):.2f}, rms {dd[ok].std():.2f} ppm",
         f"fraction recovered {dd[ok].mean() / meta['depth_ppm']:.5f}",
         f"slope {cf[0]:+.2f} +- {np.sqrt(cov[0, 0]):.2f} ppm/um; step at 4.65 um {dd[ok & up].mean() - dd[ok & np.logical_not(up)].mean():+.2f} ppm "
         f"(sd of the step {np.sqrt(dd[ok & up].var() / (ok & up).sum() + dd[ok & np.logical_not(up)].var() / (ok & np.logical_not(up)).sum()):.2f})",
         f"control depth alone (no injection, same window): mean {np.nanmean(dc):+.1f}, rms {np.nanstd(dc):.1f} ppm"]
pd.DataFrame({"wave": wi, "depth_inj": di, "depth_ctrl": dc, "recovered": dd}).to_csv(f"{HERE}/inj_fit.csv.tmp", index=False)
os.replace(f"{HERE}/inj_fit.csv.tmp", f"{HERE}/inj_fit.csv")
with open(f"{HERE}/inj_fit.log.tmp", "w") as fh:
    fh.write("\n".join(lines) + "\n")
os.replace(f"{HERE}/inj_fit.log.tmp", f"{HERE}/inj_fit.log")
print("\n".join(lines))
