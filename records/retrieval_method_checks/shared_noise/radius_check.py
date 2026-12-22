"""How far lnR0 moves in the radius integral for the rows that carry the weight, against the run's own spread of lnR0."""
import io, contextlib
import numpy as np
src = open("reweight.py").read().split("save = {}\nh = ")[0]
exec(src)
h = s["dmu"] - 2.0 * s["mu"]
iw = r["iw"] / r["iw"].sum()
diag = version("diagonal")
def best(Cs):
    m = [moments(s["mu"], h, Cs[k][0], i, k == 1) for k, i in enumerate(idx)]
    return (m[0][1] + m[1][1]) / (m[0][2] + m[1][2]), combine(m[0], m[1], True)
x0, l0 = best(diag)
R = r["theta"][:, names.index("lnR0")]
print("lnR0 sd of the control %.4f; spectra's step 0.004" % np.sqrt(iw @ (R - iw @ R) ** 2))
for nm in ("central", "central+J fixed", "high+J fixed"):
    x, l = best(version(nm)); w = iw * np.exp(l - l0 - (l - l0).max()); w /= w.sum(); o = np.argsort(-w)[:8]
    print(nm, "weighted rms move %.4f, max among the top 200 %.4f" % (np.sqrt(w @ x**2), np.abs(x[np.argsort(-w)[:200]]).max()))
    print("   top rows: w", np.round(w[o], 3), "move", np.round(x[o], 4), "control's own best move", np.round(x0[o], 4), "ln L ratio", np.round((l - l0)[o] - np.median(l - l0), 1), "iw", np.round(iw[o] * 1e3, 2))
    keep = np.abs(x) < 0.02
    print("   weight on rows moved over 0.02:", round(w[np.logical_not(keep)].sum(), 3))
