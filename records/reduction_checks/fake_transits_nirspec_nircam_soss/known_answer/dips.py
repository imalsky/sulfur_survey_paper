"""Per dip place: the correlation of the light-curve residuals without that dip's integrations, raw, smoothed and shrunk.

    dips.py NAME DETECTOR TILT_OUT      (Eureka! Python, in the folder to write to; TILT_OUT holds tilt.py's output)
"""
import pathlib, sys
GT = str(pathlib.Path(__file__).resolve().parents[1] / "tilt") + "/"
src = open(GT + "cause.py").read(); i = src.index("dtm = np.median"); src = src[:i].replace('open("tilt.py")', 'open(GT + "tilt.py")'); exec(compile(src, "cause", "exec"))
from scipy.optimize import nnls
f = np.load(f"{out}/tilt_{name}_{det}.npz"); I, J = np.triu_indices(nb, 1); d_ = np.abs(I - J); far = np.abs(np.subtract.outer(np.arange(nb), np.arange(nb)))
def corr(q):
    E = np.nan_to_num(Rz[:, q]); c = np.isfinite(Rz[:, q]).astype(float); S = (E @ E.T) / (c @ c.T); s = np.sqrt(np.diag(S)); return S / np.outer(s, s)
def smooth(C):
    y = C[I, J]; best = min(((nnls(np.stack([np.ones(len(y)), np.exp(-d_ / L)], 1), y), L) for L in (1, 2, 4, 8, 16, 32)), key=lambda v: v[0][1]); (a, b), L = best[0][0], best[1]
    R = a + b * np.exp(-far / L); R[np.arange(nb), np.arange(nb)] = 1; return R
def shrink(q, C):
    """Schafer & Strimmer (2005) correlation shrinkage towards the identity, their analytic intensity."""
    E = np.nan_to_num(Rz[:, q]); E = E - E.mean(1, keepdims=True); E /= np.sqrt((E**2).mean(1, keepdims=True)); m = E.shape[1]
    W = (E @ E.T) / m; V = ((E**2) @ (E**2).T / m - W**2) * m**2 / (m - 1) ** 3; lam = min(1, V[I, J].sum() / (W[I, J] ** 2).sum())
    S = (1 - lam) * C; S[np.arange(nb), np.arange(nb)] = 1; return S, lam
raw, smo, shr, lams = [], [], [], []
for sh in f["places"]:
    q = keep & (abs(t - p.t0 - sh * dur) > .5 * dur); C = corr(q); raw.append(C); smo.append(smooth(C)); a_, l_ = shrink(q, C); shr.append(a_); lams.append(l_)
np.savez(f"dips_{name}_{det}.npz", wl=wl, places=f["places"], z=f["amp"] / f["err"], err=f["err"], err0=f["err0"], raw=raw, smo=smo, shr=shr, lam=lams, full=smooth(corr(keep)))
print(name, det, nb, len(raw), 'shrinkage %.2f' % np.mean(lams))
