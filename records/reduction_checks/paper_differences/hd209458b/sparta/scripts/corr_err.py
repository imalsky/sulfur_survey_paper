"""Absolute and relative (channel-to-channel) depth errors of the production F444W light curves when the residuals
are correlated in time and between channels. Nothing here changes a production error.

Per channel (fitlib.load: production Stage 4 pub LCData; our orbit and trim 440; LD held at the LCData values):
least squares of c0 + c1 t + depth * S(t), S = batman derivative d flux / d depth at the fitted rp (linearised;
fitlib.Fitter.fit gives the start). The depth estimator is then a fixed linear functional w . r of the residuals.
Errors:
  white  sigma_white = rms(r) * sqrt(w.w)   (what a fit with a free scatter multiplier gives)
  block  circular moving-block bootstrap of the residual matrix, the SAME blocks for all channels, block length L
         integrations; absolute = std over draws of w . r*; relative = std of (depth_ch - mean over channels)
Also the mean between-channel residual correlation.
usage: corr_err.py
"""
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl  # noqa: E402

lc = fl.load()
nch = len(lc["wave_low"])
k = fl.keep_mask(fl.OUR_CLIP)
good = k.copy()
for ch in range(nch):
    good &= np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch])
t = lc["t"][good]
n = len(t)
R = np.empty((nch, n))
W = np.empty((nch, n))
dep = np.empty(nch)
for ch in range(nch):
    f = fl.Fitter(lc, ch)  # our orbit and clip
    v = f.fit(fit_q=False)
    rp = v["rp"] if isinstance(v, dict) else v[0]["rp"]
    p = f.p
    m = fl.batman.TransitModel(p, t) if hasattr(fl, "batman") else None
    import batman

    p.u = list(f.u)
    h = 1e-4
    p.rp = rp
    m = batman.TransitModel(p, t)
    l0 = m.light_curve(p)
    p.rp = np.sqrt(rp**2 + h)
    l1 = m.light_curve(p)
    S = (l1 - l0) / h
    fl_ = lc["flux"][ch][good] / np.nanmedian(lc["flux"][ch][good])
    tl = t - t.mean()
    X = np.c_[np.ones(n), tl, S]
    # fit around the batman curve at rp: flux = (c0 + c1 t) * l0 + depth' * S, linearised in all three
    X = np.c_[l0, l0 * tl, S]
    beta, *_ = np.linalg.lstsq(X, fl_, rcond=None)
    R[ch] = fl_ - X @ beta
    W[ch] = np.linalg.pinv(X)[2]
    dep[ch] = (rp**2 + beta[2]) * 1e6
white = np.array([np.std(R[c]) * np.sqrt(W[c] @ W[c]) for c in range(nch)]) * 1e6
C = np.corrcoef(R)
iu = np.triu_indices(nch, 1)
print(f"channels {nch}, integrations {n}; mean between-channel residual correlation {C[iu].mean():.3f} "
      f"(neighbours {np.mean([C[i, i + 1] for i in range(nch - 1)]):.3f})")
print(f"white depth error: median {np.median(white):.1f} ppm")
rng = np.random.default_rng(5)
for L in (1, 20, 60, 150, 300, 450):
    nb = int(np.ceil(n / L))
    A, Rel = [], []
    for _ in range(1000):
        st = rng.integers(0, n, nb)
        idx = ((st[:, None] + np.arange(L)[None]) % n).ravel()[:n]
        rs = R[:, idx]
        d = np.einsum("ct,ct->c", W, rs) * 1e6
        A.append(d)
        Rel.append(d - d.mean())
    A, Rel = np.array(A), np.array(Rel)
    print(f"L {L:4d}: absolute median {np.median(A.std(axis=0)):.1f} ppm; relative median {np.median(Rel.std(axis=0)):.1f} ppm; "
          f"common (mean over channels) {A.mean(axis=1).std():.1f} ppm")
