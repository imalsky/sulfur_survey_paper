"""Slow tilt of the spectrum in time: weighted slope of the bins' residuals per integration, against candidate drivers."""
import re, sys
src = open("tilt.py").read(); i = src.index("def lsq("); exec(compile(src[:i], "tilt", "exec"))
wv = np.array([1 / q**2 for *_, q in data]); u = (wl - wl.min()) / np.ptp(wl); 
Rz = np.full((nb, n), np.nan)
for k, (g, y, s) in enumerate(data):
    A = np.stack([dip(k, 0), np.ones(n), x] + ramp, 1); b = np.linalg.lstsq(A[g], y[g], rcond=None)[0]; Rz[k, g] = (y - A @ b)[g]
W = np.isfinite(Rz) * wv[:, None]; Z = np.nan_to_num(Rz)
ub = (W * u[:, None]).sum(0) / W.sum(0); du = u[:, None] - ub
T = (W * du * Z).sum(0) / (W * du**2).sum(0) * 1e6; Wh = (W * Z).sum(0) / W.sum(0) * 1e6
ok = np.isfinite(T) & np.isfinite(Wh)
def bn(v, m):
    c = np.arange(n)[ok] // m; return np.array([np.nanmean(v[ok][c == j]) for j in np.unique(c)])
dtm = np.median(np.diff(t)) * 1440; base = A[:, 0]
print("==", name, det, f"tilt noise {np.std(T[ok]):.0f} ppm per integration")
for mins in (10, 20, 40, 60):
    m = max(1, int(round(mins / dtm))); print(f"  {mins} min: tilt rms {np.std(bn(T, m)):.0f} ppm, white-noise value {np.std(T[ok]) / np.sqrt(m):.0f} | white light rms {np.std(bn(Wh, m)):.0f}, {np.std(Wh[ok]) / np.sqrt(m):.0f}")
m = max(1, int(round(15 / dtm))); tb = bn(T, m); D = np.stack([np.ones(n), x, dip(nb // 2, 0)], 1)
def clean(v):
    v = np.asarray(v, float).copy(); q = ok & np.isfinite(v); v[np.logical_not(q)] = np.nanmedian(v[q])
    lo, hi = np.percentile(v[q], [.5, 99.5]); v = np.clip(v, lo, hi); return v - D @ np.linalg.lstsq(D[q], v[q], rcond=None)[0]
out = []
for key in ["white"] + [k for k in d.data_vars if d[k].dims == ("time",)]:
    v = clean(Wh if key == "white" else d[key].values)
    if np.std(v) > 0: out.append((key, np.corrcoef(bn(v, m), tb)[0, 1]))
print("  correlation of the 15-min tilt (N=%d) with:" % len(tb), ", ".join(f"{a} {b:+.2f}" for a, b in sorted(out, key=lambda q: -abs(q[1]))))
print("  15-min tilt series:", tb.round(0).astype(int).tolist())
