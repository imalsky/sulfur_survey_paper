"""HD 209458b's MIRI depth without limb darkening, with other mid-transit times and orbits, and the size of the start-of-visit curve."""
exec(open("even209.py").read().split("R_ = np.geomspace")[0]); t, y, ld, ix = series(L, 5, 10); N = len(t) // n; T, Y = t[:N * n].reshape(N, n).mean(1), np.median(y[:N * n].reshape(N, n), 1); k = T > T[0] + .5 / 24; r = 27.; base = fitb(T[k], Y[k], ld, "lin", r)[0]; print("limb darkening", ld, "depth", round(base))
for tag, q in (("none", (0, 0)), ("half", (ld[0] / 2, ld[1] / 2)), ("1.5 times", (ld[0] * 1.5, ld[1] * 1.5))): print("  limb darkening", tag, round(fitb(T[k], Y[k], q, "lin", r)[0] - base))
for dt in (-120, -60, -20, 20, 60, 120): T0 += dt / 86400; print("  mid-transit", dt, "s:", round(fitb(T[k], Y[k], ld, "lin", r)[0] - base), "chi2", round(fitb(T[k], Y[k], ld, "lin", r)[2], 1)); T0 -= dt / 86400
i0, a0 = o["inc"], o["a"]
for di in (-.3, -.1, .1, .3): o["inc"] = i0 + di; print("  inclination", di, round(fitb(T[k], Y[k], ld, "lin", r)[0] - base)); o["inc"] = i0
for da in (-.1, .1): o["a"] = a0 + da; print("  a/R*", da, round(fitb(T[k], Y[k], ld, "lin", r)[0] - base)); o["a"] = a0
f = lambda a, b: np.median(Y[(T > T[0] + a / 24) & (T <= T[0] + b / 24)]); m = f(3, 5); print("level before first contact, ppm from hours 3-5, at hours 0-.1 .1-.25 .25-.5 .5-1 1-2 2-3 5-6.2:", [round(1e6 * (f(a, b) / m - 1)) for a, b in ((0, .1), (.1, .25), (.25, .5), (.5, 1), (1, 2), (2, 3), (5, 6.2))])
