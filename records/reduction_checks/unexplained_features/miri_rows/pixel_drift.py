"""Where in a row does the slow drift sit? Pixel light curves (linearised group steps, sky off each row) against the same column 5 rows either side: extra variance per pixel, whether pixels of one row drift together, and whether both halves of the ramp show it."""
import sys
import numpy as np
V = sys.argv[1]; z = np.load(f"/scratch/imalsky/unknowns/bfe/{V}_cube.npz"); t, q, ed = z["t"].astype(float), z["q"].astype(float), z["edges"]; print(V, q.shape, "group edges", ed, "minutes per frame %.2f" % (np.median(np.diff(t)) * 1440))
k = (t - t[0]) * 24 > .7; t, q = t[k], q[k]; q = q[:, :, 220:400]; prof = np.nanmedian(q, (0, 1, 2)); cx = int(np.argmax(prof[11:61])) + 11; far = np.abs(np.arange(72) - cx) >= 11; far[:6] = False; far[-6:] = False
q = q - np.nanmedian(q[..., far], -1, keepdims=True); q = q[..., cx - 5:cx + 6]; w = np.diff(ed).astype(float); full = np.einsum("s,tsyx->tyx", w / w.sum(), q); h = q.shape[1] // 2
if q.shape[1] >= 3: early, late = np.einsum("s,tsyx->tyx", w[1:h + 1] / w[1:h + 1].sum(), q[:, 1:h + 1]), np.einsum("s,tsyx->tyx", w[h + 1:] / w[h + 1:].sum(), q[:, h + 1:])
else: early, late = q[:, 0], q[:, -1]
rows = np.arange(220, 400); n = max(int(round(20 / (np.median(np.diff(t)) * 1440))), 1); N = len(t) // n
def rel(c, ax=None):
    """Fractional drift of each series against the five rows on either side, 20 min means with their white errors; line in time out."""
    y = c / np.nanmedian(c, 0); ny = y.shape[1]; m = np.stack([np.nanmean(np.delete(y[:, max(0, i - 5):i + 6], min(i, 5), 1), 1) for i in range(ny)], 1); r = y / m - 1; r = r - np.nanmedian(r, 0); sd = 1.4826 * np.nanmedian(np.abs(np.diff(r, axis=0)), 0) / 2**.5; r = np.where(np.abs(r) < 6 * 1.4826 * np.nanmedian(np.abs(r), 0), r, np.nan)
    b = np.nanmean(r[:N * n].reshape(N, n, *r.shape[1:]), 1); T = np.stack([np.ones(N), np.arange(N) - N / 2], 1); b = np.nan_to_num(b); sh = b.shape; b = (b.reshape(N, -1) - T @ np.linalg.lstsq(T, b.reshape(N, -1), rcond=None)[0]).reshape(sh); return b, sd / np.sqrt(n)
ok = (rows >= 232) & (rows <= 390) & (np.abs(rows - 352) > 1); flux = np.nanmedian(full, 0); sg = np.where(rows % 2 == 0, 1.0, -1.0)
def xs(b, e): return (b**2).sum(0) / (N - 2) - e**2
bR, eR = rel(full[..., 0:11].sum(-1)); alt = (bR[:, ok] * sg[ok]).mean(1); bR2 = bR - np.outer(alt, sg); print("whole row: extra drift %.0f ppm (white %.0f), odd-even out %.0f" % (np.sqrt(np.median(xs(bR, eR)[ok])) * 1e6, np.median(eR[ok]) * 1e6, np.sqrt(max(np.mean(xs(bR2, eR)[ok]), 0)) * 1e6))
bP, eP = rel(full); altp = np.einsum("tyx,y->tx", bP[:, ok], sg[ok]) / ok.sum(); bP = bP - altp[:, None] * sg[None, :, None]; X = xs(bP, eP); share = np.nanmedian(flux[ok] / flux[ok].sum(-1, keepdims=True), 0)
print("column from the centre:", np.arange(-5, 6)); np.set_printoptions(linewidth=200, suppress=True, precision=2); print("share of the row's light:", share); print("extra drift per pixel, ppm of its own flux:", np.round(np.sign(np.mean(X[ok], 0)) * np.sqrt(np.abs(np.mean(X[ok], 0))) * 1e6)); print("white error per pixel, ppm:", np.round(np.median(eP[ok], 0) * 1e6)); print("extra drift in the row's sum, ppm (pixel drift x share):", np.round(np.sign(np.mean(X[ok], 0)) * np.sqrt(np.abs(np.mean(X[ok], 0))) * share * 1e6))
c = np.zeros((11, 11)); zz = bP[:, ok]; cov = np.einsum("tyx,tyw->xw", zz, zz) / (N - 2) / ok.sum(); ex = cov - np.diag(np.mean(eP[ok]**2, 0)); dg = np.sqrt(np.clip(np.diag(ex), 1e-14, None)); print("correlation of the extra drift between pixels of one row (columns -2..2):"); print((ex / np.outer(dg, dg))[3:8, 3:8])
bE, eE = rel(early[..., :].sum(-1)); bL, eL = rel(late[..., :].sum(-1))
def odd(b): return b - np.outer((b[:, ok] * sg[ok]).mean(1), sg)
bE, bL = odd(bE), odd(bL); cEL = (bE[:, ok] * bL[:, ok]).sum(0).mean() / (N - 2); xE, xL = np.mean(xs(bE, eE)[ok]), np.mean(xs(bL, eL)[ok]); print("early and late part of the ramp: extra drift %.0f and %.0f ppm, shared part %.0f ppm (correlation %.2f)" % (np.sqrt(max(xE, 0)) * 1e6, np.sqrt(max(xL, 0)) * 1e6, np.sign(cEL) * np.sqrt(abs(cEL)) * 1e6, cEL / np.sqrt(max(xE, 1e-14) * max(xL, 1e-14))))
def corr(dy, dx):
    """Mean correlation of the extra drift between core pixels dy rows and dx columns apart; simulated independent drifts give the value the neighbour division alone makes."""
    a = zc[:, :-dy or None][:, :, : zc.shape[2] - dx]; b = zc[:, dy:][:, :, dx:]; v = (zc**2).sum(0).mean() - nc; return float((a * b).sum(0).mean() / v)
core = slice(4, 7); zc = bP[:, ok][:, :, core]; nc = (N - 2) * np.mean(eP[ok][:, core]**2); print("correlation between core pixels (rows apart, columns apart): " + ", ".join(f"({y},{x}) {corr(y, x):+.2f}" for y, x in ((1, 0), (2, 0), (3, 0), (0, 1), (1, 1), (0, 2))))
bW = odd(bR)[:, ok]; nw = (N - 2) * np.mean(eR[ok]**2); print("rows, odd-even out: 1, 2, 3 apart " + ", ".join(f"{(bW[:, :-j] * bW[:, j:]).sum(0).mean() / ((bW**2).sum(0).mean() - nw):+.2f}" for j in (1, 2, 3)) + "; odd-even in: " + ", ".join(f"{(bR[:, ok][:, :-j] * bR[:, ok][:, j:]).sum(0).mean() / ((bR[:, ok]**2).sum(0).mean() - nw):+.2f}" for j in (1, 2, 3)))
rng = np.random.default_rng(0); g = 1 + 4e-4 * np.cumsum(rng.standard_normal((N * n, 180)), 0) / np.sqrt(n * 4); gb, _ = rel(g); print("the same for simulated independent rows: " + ", ".join(f"{(gb[:, ok][:, :-j] * gb[:, ok][:, j:]).sum(0).mean() / (gb[:, ok]**2).sum(0).mean():+.2f}" for j in (1, 2, 3)))
