"""Pixel cut-outs -> row light curves under a chosen treatment of the background, aperture and the flagged pixel."""
from rl import *
COL = np.arange(4, 68)


def rates(v="prod", tag="w107", n=10):
    fs = [W + f"rate/{tag}_seg{i:03d}_{v}.npz" for i in range(1, n + 1)]
    z = [np.load(f) for f in fs]; r0 = int(z[0]["row0"])
    return np.concatenate([a["rate"] for a in z]).astype(float), np.concatenate([a["dq"] for a in z]), r0


def rowflux(r, dq, r0, L, bg="mean", bgcols=None, ap=(31, 41), flagged="drop", method="box", rows=None):
    """Row fluxes [int,row]. flagged: drop (masked), interp (mean of the rows above and below, scaled), use (as measured).
    A pixel missing in single integrations is filled from its own time median scaled by the row."""
    static = ((dq & 1) > 0).mean(0) > 0.5
    bgc = np.isin(COL, bgcols) if bgcols is not None else ((COL >= 11) & (COL < 25)) | ((COL >= 48) & (COL < 60))
    b = np.where(static[None], np.nan, r)[:, :, bgc]
    med = np.nanmedian(b, 2, keepdims=True); mad = 1.4826 * np.nanmedian(np.abs(b - med), 2, keepdims=True)
    b = np.where(np.abs(b - med) > 5 * mad, np.nan, b); lev = np.nanmean(b, 2) if bg == "mean" else np.nanmedian(b, 2)
    d = r - lev[:, :, None]; A = (COL >= ap[0]) & (COL <= ap[1]); d = d[:, :, A].copy(); st = static[:, A]; bad = ((dq[:, :, A] & 1) > 0) | np.logical_not(np.isfinite(d))
    d[:, st] = np.where(np.isfinite(d[:, st]), d[:, st], 0.0); bad &= np.logical_not(st)
    m = np.nanmedian(np.where(bad, np.nan, d), 0)
    rowlev = np.nansum(np.where(bad, m, d), 2) / np.nansum(m, 1)
    s = 1.4826 * np.nanmedian(np.abs(np.diff(d, axis=0)), 0) / 2 ** .5
    out = np.abs(d - m * rowlev[:, :, None]) > 7 * s
    d = np.where(bad | out, m * rowlev[:, :, None], d)
    w = np.ones(d.shape[1:]) if method == "box" else m / np.maximum(s, 1e-9) ** 2 * 1.0
    w = np.where(np.isfinite(w), w, 0)
    if flagged == "drop": w = np.where(st, 0, w)
    if flagged == "interp":
        for i, j in zip(*np.nonzero(st)):
            if 0 < i < d.shape[1] - 1: 
                e = 0.5 * (d[:, i - 1, j] + d[:, i + 1, j]); d[:, i, j] = e
                w[i, j] = 0.5 * (w[i - 1, j] + w[i + 1, j])
    f = (d * w).sum(2); R = np.arange(r0, r0 + r.shape[1])
    return f, R


def bins(L, f, R, drop=(), edges=None, **kw):
    """Depth and error of each published bin: sum of the row fluxes inside, rows in `drop` left out (as Eureka! with a mask)."""
    w = dict(zip(L["x"].astype(int), L["wave"])); o = []
    for a, b in (L["edges"] if edges is None else edges):
        k = [i for i, r in enumerate(R) if r in w and a <= w[r] < b and r not in drop]; full = [r for r in w if a <= w[r] < b]
        o.append(fit(L, 0.5 * (a + b), f[:, k].sum(1), **kw) if k and min(full) >= R[0] and max(full) <= R[-1] else (np.nan, np.nan))
    return np.array(o)
