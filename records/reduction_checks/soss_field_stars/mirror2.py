import sys; exec(open(sys.argv[1] + "/mirror.py").read().split("a, b = wu[1263]")[0].replace("for shift in", "for shift in () and").replace('print("order 0', 'pass; ("order 0'))
def depth(f):
    x_ = tu - t0; p = np.polyfit(x_[out], f[out], 1); g = f / np.polyval(p, x_); return (1 - g[full].mean()) * 1e6, np.hypot(g[out].std() / full.sum() ** .5, g[out].std() / out.sum() ** .5) * 1e6
def lc(f, s): return np.nansum(np.where(np.abs(f[:, s] / np.nanmedian(f[:, s], 0) - 1) < .1, f[:, s], np.nanmedian(f[:, s], 0)), 1)
for lab, c0, c1, sides in (("mirrored block, columns 1242-1262", 1242, 1263, ((1200, 1236), (1268, 1304))), ("true order 0, columns 783-797", 783, 798, ((745, 775), (805, 835)))):
    s = np.arange(c0, c1); o = np.r_[tuple(np.arange(*z_) for z_ in sides)]; print(lab, "%.4f-%.4f um: depth there minus the depth in the columns on either side" % (wu[c1 - 1], wu[c0]))
    for n, f in (("record light curves", ft), ("our light curves", fu)): d1, e1 = depth(lc(f, s)); d2, e2 = depth(lc(f, o)); print("    %-20s %+.0f +- %.0f ppm" % (n, d1 - d2, np.hypot(e1, e2)))
    print("    record minus ours, same photons: %+.0f" % ((depth(lc(ft, s))[0] - depth(lc(ft, o))[0]) - (depth(lc(fu, s))[0] - depth(lc(fu, o))[0])))
    a, b = wu[c1 - 1], wu[c0]
    for n, (wl, d, e) in S.items():
        i = (wl > a - .001) & (wl < b + .001); j = ((wl > wu[sides[1][1]]) & (wl < wu[sides[1][0]])) | ((wl > wu[sides[0][1]]) & (wl < wu[sides[0][0]]))
        if i.any() and j.any(): print("    %-20s %+.0f +- %.0f ppm (%d and %d points)" % (n + " spectrum", np.average(d[i], weights=1 / e[i] ** 2) - np.average(d[j], weights=1 / e[j] ** 2), np.hypot(np.sum(1 / e[i] ** 2) ** -.5, np.sum(1 / e[j] ** 2) ** -.5), i.sum(), j.sum()))
