"""Column-level transit depths of a visit, whole transit and halves, at the white-light ramp rate; all linear in the flux."""
import sys
from types import SimpleNamespace
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/covariance")
import lib
X = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/excess/"

def load(p):
    z = np.load(X + f"col_{p}.npz"); epf, _ = lib.settings(p + "_F322W2")
    d = SimpleNamespace(**{k: z[k] for k in z}); d.epf = epf; d.t = d.t_int.mean(1); d.r1 = float(epf["r1"]) if "r1" in epf else None
    d.mid = 0.5 * (d.lo + d.hi); return d

def filt(d, ld, depth, keep=None):
    """Return the depth filter over the kept points: filter @ (normalised flux) = depth change from ``depth``."""
    e = SimpleNamespace(epf=d.epf, ld=[ld], t_int=d.t_int)
    f0 = lib.transit(e, 0, depth); g = (lib.transit(e, 0, depth + 1e-5) - f0) / 1e-5
    c = [g, f0, f0 * (d.t - d.t.mean())] + ([f0 * np.exp(-d.r1 * (d.t - d.t0start))] if d.r1 else [])
    k = np.ones(len(d.t), bool) if keep is None else keep
    P = np.zeros(len(d.t)); P[k] = np.linalg.pinv(np.stack(c, 1)[k])[0]
    return P, f0

def depths(d, F, wl, depth, keep=None):
    """Depths [n] of light curves F [n, t] at wavelengths wl. The filter is linear; the baseline level comes from the fit."""
    out, Ps = np.empty(len(F)), np.empty(F.shape)
    for i in range(len(F)):
        ld = [np.interp(wl[i], d.mid, d.ld[:, q]) for q in (0, 1)]
        P, f0 = filt(d, ld, depth, keep); oot = f0 > 1 - 1e-9
        n = F[i] / F[i][oot].mean()
        for _ in range(2): n = n / (1 + 0)  # level: divide by fitted c0 below
        e = SimpleNamespace(epf=d.epf, ld=[ld], t_int=d.t_int)
        k = np.ones(len(d.t), bool) if keep is None else keep
        c = [f0, f0 * (d.t - d.t.mean())] + ([f0 * np.exp(-d.r1 * (d.t - d.t0start))] if d.r1 else [])
        c0 = np.linalg.lstsq(np.stack(c, 1)[k], n[k], rcond=None)[0][0]
        out[i] = depth + P @ (n / c0); Ps[i] = P
    return out, Ps
