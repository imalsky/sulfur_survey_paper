"""Recover the record's decorrelation series from its own model curves. The record's fit is
c0 (1 + c1 dt)(1 + r0 exp(-r1 t))(1 + a ypos)(1 + b ywidth) T(rp, LD), with ypos and ywidth common to all 28
channels. Alternate: fit each model curve with regressors (two common series); then solve the two series at
each time from all channels by linear least squares. Start from the high-passed residual SVD.
Then fit each model curve with the recovered series, and the record's light curves with them.
Output: depth of the model curve with the series, against the published depth.
"""

import numpy as np
import pandas as pd
from scipy.ndimage import median_filter

import lcfit as L

NCH = 28
tr, dr, er, kr, mod = L.record(nchan=NCH)
ld_r = L.record_ld(nchan=NCH)
pub = pd.read_csv(L.P + "records/published_spectra/pass_bar_references/WASP-39b/MIRI_LRS_Eureka_pinned.csv")
dpub = pub["rp/rs"].to_numpy() ** 2 * 1e6
epub = (pub["rp/rs"] * (pub["rp/rs_err_low"] + pub["rp/rs_err_hih"])).to_numpy() * 1e6
REC_ORB = dict(t0=59791.1120684 + 49 * 4.0552842, a=11.39, inc=87.7369)
F = L.Fitter(tr, orb=REC_ORB, per=4.0552842)
km = np.isfinite(mod).all(axis=0)
y = mod / np.nanmedian(mod[:, km], axis=1)[:, None]


import sys

FIX = len(sys.argv) > 1 and sys.argv[1] == "fixpub"
rp_pub = pub["rp/rs"].to_numpy()


def fit_all(regs):
    """Fit every channel with the regressors regs and return the list of fit results."""
    out = []
    for i in range(NCH):
        ez = np.full(tr.size, 1e-6)
        out.append(
            F.fit(y[i], ez, km, ld_r[i], ld_free=True, ld_sigma=10.0, regs=regs, rp_fixed=rp_pub[i] if FIX else None)
        )
    return out


fits = fit_all(())
R = np.array([(y[i] - f["model"]) for i, f in enumerate(fits)])
R[:, np.logical_not(km)] = 0.0
U, S, Vt = np.linalg.svd(R - median_filter(R, size=(1, 31)), full_matrices=False)
print("high-pass singular values", np.round(S[:5] * 1e6, 1))
regs = [Vt[0], Vt[1]]
for it in range(12):
    fits = fit_all(regs)
    # residual of each curve without the regressor terms, as log ratio
    resid_rms = [np.sqrt(np.mean((y[i][km] - f["model"][km]) ** 2)) * 1e6 for i, f in enumerate(fits)]
    nb = len(fits[0]["x"]) - 2
    A = np.array([f["x"][nb : nb + 2] for f in fits])  # NCH x 2 coefficients
    base = []
    for i, f in enumerate(fits):
        x = f["x"].copy()
        x[nb : nb + 2] = 0.0
        base.append(f["model"] / np.prod([1 + f["x"][nb + j] * regs[j] for j in range(2)], axis=0))
    base = np.array(base)
    Q = y / base - 1.0  # = a_i yp + b_i yw (to first order)
    new, *_ = np.linalg.lstsq(A, Q, rcond=None)
    regs = [new[0], new[1]]
    print(f"iter {it}: median resid rms {np.median(resid_rms):.2f} ppm, max {np.max(resid_rms):.2f}", flush=True)
fits = fit_all(regs)
np.save(
    L.P + "records/reduction_checks/baseline_miri/blue_bins/recovered_regs" + ("_fixpub" if FIX else "") + ".npy",
    np.array(regs),
)
rows = []
Fc = L.Fitter(tr, orb=REC_ORB, per=4.0552842)
for i, f in enumerate(fits):
    lc = Fc.fit(dr[i], er[i], kr[i], ld_r[i], ld_free=True, regs=regs)
    rows.append(
        dict(
            ch=i,
            wave=pub.wave[i],
            pub=dpub[i],
            epub=epub[i],
            model_regs=f["depth"],
            resid_rms=np.sqrt(np.mean((y[i][km] - f["model"][km]) ** 2)) * 1e6,
            u1=f["x"][3],
            u2=f["x"][4],
            lc_regs=lc["depth"],
            lc_u1=lc["x"][3],
            lc_u2=lc["x"][4],
        )
    )
o = pd.DataFrame(rows)
o["model-pub"] = o.model_regs - o.pub
o["lc-pub"] = o.lc_regs - o.pub
o.to_csv(
    L.P + "records/reduction_checks/baseline_miri/blue_bins/exp4_recover_regs" + ("_fixpub" if FIX else "") + ".csv",
    index=False,
)
pd.set_option("display.width", 250)
print(o.round(2).to_string())
