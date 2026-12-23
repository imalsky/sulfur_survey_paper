"""Depth change of each bin when the transit time is held 9.3 s and 4.65 s wrong (white-noise weights, line baseline)."""
src = open("tilt.py").read(); i = src.index("def lsq("); exec(compile(src[:i], "tilt", "exec"))
u = (wl - wl.min()) / np.ptp(wl) - .5; o = []
def dep(k, g, y, sh): A = np.stack([dip(k, sh), np.ones(n), x] + ramp, 1)[g]; return -np.linalg.lstsq(A, y[g], rcond=None)[0][0] * 1e6
for sec in (4.65, 9.3):
    d1 = np.array([max((dep(k, g, y, q * sec / 86400) - dep(k, g, y, 0.) for q in (1, -1)), key=abs) for k, (g, y, s) in enumerate(data)]); o.append(f"{sec} s: mean {d1.mean():+.1f}, tilt {np.polyfit(u, d1, 1)[0]:+.1f}, largest bin {abs(d1).max():.1f} ppm")
print("T0", name, det, " | ".join(o))
