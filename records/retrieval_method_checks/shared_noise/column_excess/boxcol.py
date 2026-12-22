import numpy as np, cl
from colscale import hp
for p in ("HD189733b", "HD209458b"):
    d = cl.load(p); u = (d.wave > d.lo[0]) & (d.wave < 3.98); ref = float(d.epf["rp"]) ** 2; w = d.wave[u]
    S = d.S[u].astype(float); print(p, "stdspec finite", np.isfinite(S).mean(), "box over optimal flux", np.median(S / d.F[u]))
    q = np.load(cl.X + f"depth_{p}.npz"); E = hp(q["full"], 20)
    P, f0 = cl.filt(d, [np.interp(3.2, d.mid, d.ld[:, k]) for k in (0, 1)], ref); base = np.stack([f0, f0 * (d.t - d.t.mean()), f0 * np.exp(-(d.r1 or 5) * (d.t - d.t0start)), 1 - f0], 1)
    H = np.eye(len(d.t)) - base @ np.linalg.pinv(base); dof = len(d.t) - 4
    ns = S / S.mean(1)[:, None]; no = d.F[u] / d.F[u].mean(1)[:, None]
    eo, es = hp(no @ P, 20), hp(ns @ P, 20); ro, rs = no @ H, ns @ H
    k = np.abs(es) < 5 * 1.48 * np.median(np.abs(es)); w = [(ro * ro).sum(1)[k].mean(), (rs * rs).sum(1)[k].mean(), (ro * rs).sum(1)[k].mean()]; w = np.array(w) / dof * (P @ P) * 0.98
    print("  excess (total - noise), ppm2: optimal %.0f, box %.0f, shared %.0f; columns %d; correlation of the excesses %.2f" % (*(np.array([eo[k].var() - w[0], es[k].var() - w[1], np.mean(eo[k] * es[k]) - w[2]]) * 1e12), k.sum(), (np.mean(eo[k] * es[k]) - w[2]) / np.sqrt((eo[k].var() - w[0]) * (es[k].var() - w[1]))))
    for l in (1, 2, 3): print("  lag", l, "excess autocovariance over the excess: %.2f" % ((np.mean(eo[l:] * eo[:-l]) - (ro[l:] * ro[:-l]).sum(1).mean() / dof * (P @ P)) / (eo.var() - w[0])), end="")
    F = np.median(d.F[u], 1); ls = np.log(F); s1 = hp(ls, 20); g = np.gradient(ls); print("\n  r of the excess with: flux high-pass %.3f, flux gradient %.3f, 1/flux %.3f; masked-pixel proxy box/opt %.3f; error %.3f" % (np.corrcoef(eo, s1)[0, 1], np.corrcoef(eo, g)[0, 1], np.corrcoef(eo, hp(1 / F * F.mean(), 20))[0, 1], np.corrcoef(eo[k], hp(np.median(S / d.F[u], 1), 20)[k])[0, 1], len(eo) ** -.5))
    # tails: is the excess carried by few columns?
    z = eo / np.sqrt((ro * ro).sum(1) / dof * (P @ P)); print("  z of columns: sd %.2f, MAD sd %.2f, |z|>4: %d, >6: %d; variance without |z|>4 %.2f" % (z.std(), 1.48 * np.median(np.abs(z - np.median(z))), (abs(z) > 4).sum(), (abs(z) > 6).sum(), z[abs(z) < 4].var()))
    b = np.argsort(-abs(z))[:15]; print("  worst columns", [(int(q["x"][i]), round(float(z[i]), 1)) for i in b])
