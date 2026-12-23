import sys, csv; exec(open(sys.argv[1] + "/predict.py").read().split("ED = ")[0].replace("import sys; ", "", 1))
import warnings; warnings.simplefilter("ignore")
z = np.load(O + "sub96.npz"); ft, wt, tt, fu, wu, tu = (z[k] for k in ("ft", "wt", "tt", "fu", "wu", "tu"))
if np.nanmean(np.diff(wt)) > 0: ft, wt = ft[:, ::-1], wt[::-1]     # theirs runs blue to red; ours follows the detector
t0, half = 59751.32463, 2.4264 / 48; out = (np.abs(tu - t0) > half + .01) & (np.arange(tu.size) > 4); full = np.abs(tu - t0) < half * .62
print("integrations out", out.sum(), "in full transit", full.sum())
fr = Frame("WASP-96b"); H0 = HALF; F35 = fr.box(fr.d, fr.cen[1]); ims = {i: fr.image(i)[0] for i in range(len(fr.off[0])) if fr.off[0][i] == "4990044874536787328"}; im = list(ims.values())[0]; c35 = fr.box(im, fr.cen[1])
Su, St = np.nanmedian(fu[out], 0), np.nanmedian(ft[out], 0)
def box(im, h):
    g = globals(); old = g["HALF"]; g["HALF"] = h; r = Frame.box(im, fr.cen[1]); g["HALF"] = old; return r
F30, c30 = box(fr.d, 15.0), box(im, 15.0)
q = (wu > 1.02) & (wu < 2.8) & (F35 > 100) & np.isfinite(St) & (St > 0); print("our Stage 3 spectrum over our deep-frame box sum: median %.4f" % np.nanmedian((Su / F35)[q]))
r = St / (Su * F30 / F35); ED2 = np.arange(1.0, 2.81, .1)
print("their corrected stellar flux over our uncorrected flux in the same 30 px box, minus 1, per cent; and minus the predicted neighbour share, per cent")
for a in ED2[:-1]:
    s = (wu >= a) & (wu < a + .1) & q; print("  %.1f um: %+.2f  predicted %+.2f" % (a, 100 * (np.nanmedian(r[s]) - 1), -100 * np.nanmedian((c30 / F30)[s])))
s = q & np.logical_not((wu > 2.03) & (wu < 2.07)); y = (r - 1)[s]; T = (-c30 / F30)[s]; X = np.stack([T, np.ones(T.size), wu[s] - 1.9, (wu[s] - 1.9) ** 2], 1); ok = np.abs(y - np.median(y)) < .03
for n in (2, 3, 4): p = np.linalg.lstsq(X[ok][:, :n], y[ok], rcond=None)[0]; print("  share of the predicted neighbour that the record removed, with a baseline of %d terms: %.2f" % (n - 1, p[0]))
# depths without a light-curve model
lo, hi = [np.loadtxt(D + "WASP-96b_SOSS/spectrum/SOSS_ORDER1_R100.csv", delimiter=",", skiprows=1)[:, k] for k in (2, 3)]; w0, w1 = lo[::3], hi[2::3]; n = min(len(w0), len(w1)); rows = []
def depth(f):   # line through the out-of-transit points, mean of full transit
    x = tu - t0; p = np.polyfit(x[out], f[out], 1); g = f / np.polyval(p, x); return (1 - g[full].mean()) * 1e6, np.hypot(g[out].std() / full.sum() ** .5, g[out].std() / out.sum() ** .5) * 1e6
for a, b in zip(w0[:n], w1[:n]):
    s = (wu >= a) & (wu < b) & q & np.logical_not((wu > 2.0437) & (wu < 2.0584))
    if a < 1.02 or s.sum() < 5: continue
    B = [np.nansum(np.where(np.isfinite(g[:, s]) & (np.abs(g[:, s] / np.nanmedian(g[:, s], 0) - 1) < .1), g[:, s], np.nanmedian(g[:, s], 0)), 1) for g in (fu, ft)]; d1, e1 = depth(B[0]); d2, e2 = depth(B[1]); d3, _ = depth(B[0] - np.nansum(c35[s])); dd = depth(B[1] / B[1][out].mean() - B[0] / B[0][out].mean() + 1)[1]
    rows.append((.5 * (a + b), d1, d2, d3, e1, dd))
R = np.array(rows); print("wl, theirs minus ours ppm, theirs minus (ours corrected) ppm, error of the difference")
for x in R: print("  %.3f %+.0f %+.0f (%.0f)" % (x[0], x[2] - x[1], x[2] - x[3], x[5]))
T = R[:, 3] - R[:, 1]
for top in (2.0, 2.8):
    s = R[:, 0] < top; w = 1 / R[s, 5] ** 2
    for lab, y in (("ours", (R[:, 2] - R[:, 1])[s]), ("ours corrected", (R[:, 2] - R[:, 3])[s])):
        y0 = y - np.average(y, weights=w); A = np.stack([T[s], np.ones(s.sum())], 1) * np.sqrt(w)[:, None]; C = np.linalg.inv(A.T @ A); p = C @ A.T @ (y * np.sqrt(w)); x2 = ((y - p[0] * T[s] - p[1]) ** 2 * w).sum() / (s.sum() - 2)
        print("1.02-%.1f um, %d bins, theirs minus %-15s: chi2 about a constant %.1f, scatter %.0f ppm, share of the template left %+.2f +- %.2f (errors scaled by %.2f)" % (top, s.sum(), lab, (w * y0 ** 2).sum(), np.sqrt(np.average(y0 ** 2, weights=w)), p[0], np.sqrt(C[0, 0] * max(x2, 1)), np.sqrt(max(x2, 1))))
