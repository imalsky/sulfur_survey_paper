"""Line or curve in time: BIC of the white light and of all bins together, and what the curve does to the spectrum."""
src = open("tilt.py").read(); i = src.index("def lsq("); exec(compile(src[:i], "tilt", "exec"))
xx = x / np.ptp(x[keep]); u = (wl - wl.min()) / np.ptp(wl) - .5
def fit(cols, y, s, g):
    A = np.stack(cols, 1)[g]; N = np.linalg.inv(A.T @ A); b = N @ (A.T @ y[g]); return b, np.sqrt(np.diag(N)) * s, ((y[g] - A @ b) ** 2).sum() / s**2, g.sum()
Y = np.array([np.where(g, y, np.nan) for g, y, _ in data]); wt = np.array([1 / q**2 for *_, q in data])[:, None]
gw = np.isfinite(Y).any(0); wy = np.nansum(Y * wt, 0) / np.maximum((np.isfinite(Y) * wt).sum(0), 1e-30)
k0 = nb // 2; W = {}
for q in (1, 2, 3):
    c = [dip(k0, 0), np.ones(n)] + [xx**j for j in range(1, q + 1)] + ramp
    b = fit(c, wy, 1.0, gw); r = wy[gw] - np.stack(c, 1)[gw] @ b[0]; sg = W.get("s") or 1.4826 * np.median(abs(np.diff(r))) / np.sqrt(2); W["s"] = sg
    m = max(1, int(round(10 / 1440 / dt))); rb = np.add.reduceat(r, np.arange(0, len(r), m)) / m; beta = np.std(rb[:-1]) / (sg / np.sqrt(m)); W.setdefault("beta", max(beta, 1)); W[q] = (r**2).sum() / sg**2 / W["beta"]**2, b[0][0] * 1e6
C = {q: 0.0 for q in (1, 2)}; D = {1: [], 2: []}; e = []
for k, (g, y, s) in enumerate(data):
    for q in (1, 2):
        b, er, c2, N = fit([dip(k, 0), np.ones(n)] + [xx**j for j in range(1, q + 1)] + ramp, y, s, g); C[q] += c2; D[q].append(b[0] * 1e6)
        if q == 2: e.append(er[0] * 1e6)
d2 = np.array(D[2]) - np.array(D[1]); e = np.array(e); co = np.polyfit(u, d2, 1, w=1 / e)
print(f"BQ {name:16s} {det:10s} white light, red-noise scaled: BIC(line)-BIC(curve) {W[1][0]-W[2][0]-np.log(gw.sum()):+6.1f}, curve-cubic {W[2][0]-W[3][0]-np.log(gw.sum()):+6.1f} | bins summed: chi2 gain {C[1]-C[2]:6.1f} for {nb} terms | depth shift {co[1]:+.0f} ppm, tilt {co[0]:+.0f} ppm across band, rest rms {np.std(d2-np.polyval(co,u)):.0f} (bin error {np.median(e):.0f})")
