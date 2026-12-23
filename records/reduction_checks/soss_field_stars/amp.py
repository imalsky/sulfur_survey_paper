"""Is a predicted neighbour really there, and how bright? Per 64-column chunk the order-1 spatial profile (divided by the box flux) is fitted as
the profile of a neighbour-free visit (HAT-P-12b or WASP-107b), its shift and scale, a line, and k times the predicted neighbour image, |u| > 14 px only."""
import sys; exec(open(sys.argv[1] + "/predict.py").read().split("ED = ")[0].replace("import sys; ", "", 1))
fr = {v: Frame(v) for v in HOST}
U = np.arange(-60, 61)
def prof(im, cen, F):
    P = np.full((2048, U.size), np.nan)
    for k in range(6, 2042):
        if F[k] > 0: P[k] = np.interp(U + cen[k], np.arange(im.shape[0]), im[:, k], left=np.nan, right=np.nan) / F[k]
    return P
CH = [(a, a + 64) for a in range(16, 2000, 64)]
P = {v: prof(f_.d, f_.cen[1], f_.F) for v, f_ in fr.items()}
def chunk(M, a, b):
    with np.errstate(all="ignore"):
        import warnings; warnings.simplefilter("ignore"); return np.nanmedian(M[a:b], 0)
def fit(v, i, ref, ulo=-58, uhi=40):
    im = fr[v].image(i)[0]; C = prof(im, fr[v].cen[1], fr[v].F); out = []
    for a, b in CH:
        y, p, c = chunk(P[v], a, b), chunk(P[ref], a, b), np.nanmean(C[a:b], 0)
        up = fr[v].cen[2][(a + b) // 2] - fr[v].cen[1][(a + b) // 2] if v != "WASP-166b" else fr["WASP-107b"].cen[2][(a + b) // 2] - fr["WASP-107b"].cen[1][(a + b) // 2]
        ok = np.isfinite(y) & np.isfinite(np.gradient(p)) & np.isfinite(p) & np.isfinite(c) & (np.abs(U) > 14) & (U > ulo) & (U < min(uhi, (up if np.isfinite(up) else 200) - 24))
        if ok.sum() < 20 or np.nanmax(c[ok]) < 2e-6: out.append((np.nan, np.nan, 0)); continue
        G = np.stack([p, np.gradient(p), np.ones(U.size), U / 50.0, c], 1)[ok]; w = 1 / np.sqrt(y[ok].clip(1e-7) + 2e-5)
        s, _, rk, _ = np.linalg.lstsq(G * w[:, None], y[ok] * w, rcond=None); res = (y[ok] - G @ s) * w; cov = np.linalg.pinv((G * w[:, None]).T @ (G * w[:, None])) * (res @ res) / max(ok.sum() - 5, 1) * 3
        out.append((s[4], np.sqrt(cov[4, 4]), np.nansum(np.where(np.abs(U) < 17.5, c, 0))))
    return np.array(out)
if __name__ == "__main__":
    import pickle; SP = pickle.load(open(O + "predict.pkl", "rb"))
    for v in ["WASP-96b", "WASP-39b", "TOI-1130b", "WASP-166b"]:
        for m, i, te, rpi in sorted(SP[v]["stars"], reverse=True)[:4]:
            if m < 3: continue
            for ref in ("HAT-P-12b", "WASP-107b"):
                q = fit(v, i, ref); ok = np.isfinite(q[:, 0]) & (q[:, 1] < 0.7); w = 1 / (q[ok, 1] ** 2 + .05 ** 2)
                if ok.any(): print(v, fr[v].off[0][i], "ref", ref, "k = %.2f +- %.2f (scatter %.2f, %d chunks) |" % ((q[ok, 0] * w).sum() / w.sum(), w.sum() ** -.5, q[ok, 0].std(), ok.sum()), " ".join("%.2f:%.2f(%.2f)" % (fr[v].wl1[(a + b) // 2], *z[:2]) for (a, b), z, g in zip(CH, q, ok) if g))
                else: print(v, fr[v].off[0][i], "ref", ref, "no chunk constrains it")
