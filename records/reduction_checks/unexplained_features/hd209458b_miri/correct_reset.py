"""Take the after-reset signal E(step, charge of the previous ramp) off the raw MIRI ramps and measure the transit again: do early and late readings then agree, and how far does the full ramp move, bin by bin?"""
import contextlib, io, sys
import numpy as np, pandas as pd
with contextlib.redirect_stdout(io.StringIO()): exec(open("universal.py").read().split("hw = O[")[0])
base = open("groups_depth.py").read().split("\nap = z[")[0].replace(".npz\")", "_rows.npz\")", 1).replace('rows = z["rows"]', "rows = None"); NJ = 10; T = {}
def sl(a, g0, g1): q_ = np.arange(g0, g1); return a[:, g0:g1] @ ((q_ - q_.mean()) / ((q_ - q_.mean())**2).sum())
for V in ("WASP-107b", "WASP-80b", "WASP-39b", "HAT-P-12b", "HD209458b"):
    sys.argv = ["x", V]
    with contextlib.redirect_stdout(io.StringIO()): exec(base)
    ap = z["ap"].astype(np.float32); ng = ap.shape[1]; lo_ = np.arange(5, 10, .25); rows_ = []
    for l_ in lo_:
        k_ = (wrow >= l_) & (wrow < l_ + .25); a = ap[:, :, k_].astype(float).sum(-1) / k_.sum(); D_ = a[:, -2] - a[:, 0]; D_ = pd.Series(np.r_[D_[0], D_[:-1]]).rolling(15, center=True, min_periods=1).median().to_numpy(); c = np.zeros_like(a)
        for j in range(min(NJ, ng - 1)): c[:, j + 1:] += np.exp(np.polyval(P_[j], np.log(np.clip(D_, 3e3, None) / 5e4)))[:, None]
        r_ = {}
        for nm, y in (("raw", a), ("cor", a - c)):
            r_[nm] = (depth(y[:, ng - 2] - y[:, 1]), depth(sl(y, 1, min(6, ng - 1))), depth(sl(y, 12, ng - 1)) if ng > 14 else (np.nan,) * 3)
        rows_.append((l_, np.median(D_), *[v_ for nm in ("raw", "cor") for d_ in r_[nm] for v_ in d_[:2]]))
    t_ = pd.DataFrame(rows_, columns="wl D full efull early eearly late elate cfull cefull cearly ceearly clate celate".split()); T[V] = t_
    if ng > 14:
        for a_, b_, n_ in (("early", "late", "raw"), ("cearly", "clate", "corrected")):
            x = 100 * (t_[a_] / t_[b_] - 1); e_ = 100 * np.hypot(t_["e" + "early"], t_["elate"]) / t_["late"]; f_ = lambda s_: "%+.2f +- %.2f" % ((x / e_**2)[s_].sum() / (1 / e_**2)[s_].sum(), (1 / e_**2)[s_].sum()**-.5); print(f"{V:10s} early against late, {n_:9s}: chi2 {((x / e_)**2).sum():5.1f} for {len(x)}; mean {f_(t_.wl > 0)} %, 5-6 um {f_(t_.wl < 6)}, 6-7.5 {f_((t_.wl >= 6) & (t_.wl < 7.5))}, 7.5-10 {f_(t_.wl >= 7.5)}")
    print(f"{V:10s} change of the full ramp's depth, ppm, by 0.25 um bin from 5 um:", np.round(t_.cfull - t_["full"]).astype(int).to_numpy())
pd.concat(T).to_csv("evidence/correct_reset.csv")
