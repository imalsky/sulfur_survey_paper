"""HD 209458b's MIRI depth against the orbit: the depth at the orbit each NIRCam visit prefers, and the joint fit of the ingress with the NIRCam orbit as a prior."""
exec(open("even209.py").read().split("R_ = np.geomspace")[0]); from scipy.optimize import least_squares
def setorb(a, b): o["a"], o["inc"] = a, np.degrees(np.arccos(b / a))
a0, b0 = o["a"], o["a"] * np.cos(np.radians(o["inc"])); print("orbit used", a0, b0, "T0 in the light curve's own time", T0)
for lo, hi in ((5, 10), (5, 6), (9, 10)):
    t, y, ld, ix = series(L, lo, hi); N = len(t) // n; T, Y = t[:N * n].reshape(N, n).mean(1), np.median(y[:N * n].reshape(N, n), 1); k = T > T[0] + .5 / 24; r = 27.; setorb(a0, b0); base = fitb(T[k], Y[k], ld, "lin", r); print(f"\n{lo}-{hi} um: depth {base[0]:.0f}, chi2 {base[2]:.1f}")
    for tag, a, b in (("F322W2's own orbit", 8.8758, .4955), ("F444W's own orbit", 8.8007, .5088), ("a/R* + 0.03", a0 + .03, b0), ("a/R* - 0.03", a0 - .03, b0), ("b + 0.005", a0, b0 + .005), ("b - 0.005", a0, b0 - .005)): setorb(a, b); q = fitb(T[k], Y[k], ld, "lin", r); print(f"  {tag:20s} {q[0] - base[0]:+.0f} ppm, chi2 {q[2] - base[2]:+.1f}")
    # free mid-transit (3 s prior from NIRCam) and orbit along and across the duration line
    if lo == 5 and hi == 10:
        T00 = T0
        for a in np.arange(8.70, 9.01, .05):
            best = min(((lambda q: (q[2], q[0], b, dt))((setorb(a, b), globals().__setitem__("T0", T00 + dt / 86400), fitb(T[k], Y[k], ld, "lin", r))[2]) for b in np.arange(b0 - .04, b0 + .0401, .008) for dt in (-20, -10, 0, 10, 20))); print(f"  a/R* {a:.2f}: best b {best[2]:.3f}, mid-transit {best[3]:+d} s, chi2 {best[0] - base[2]:+.1f}, depth {best[1] - base[0]:+.0f}")
        T0 = T00
