"""Check the refit against the production depths and errors, and compare block lengths."""
import numpy as np
import lib

for g in lib.VISITS:
    d = lib.load(g)
    tab, row = lib.survey_table(g, d.lo, d.hi)
    use = row >= 0
    dep = np.full(len(row), np.median(tab["rp/rs"]) ** 2)
    dep[use] = tab["rp/rs"].values[row[use]] ** 2
    lib.linear_fits(d, dep)
    sd = d.sd_white
    m, s, res = lib.fit(d, d.F, sd)
    # the depth change is relative to the baseline level c0, 1 within 1e-2
    q = (tab["rp/rs"] * (tab["rp/rs_err_low"] + tab["rp/rs_err_hih"])).values[row[use]] * lib.PPM
    print(g, "bins", len(row), "used", use.sum(), "points", len(d.t), "point min", round(d.cad_min, 3))
    print("  depth refit - production, ppm: median %.1f sd %.1f max %.1f" % (np.median(m[use]) * 1e6, m[use].std() * 1e6, abs(m[use]).max() * 1e6))
    print("  error refit / quoted: median %.3f range %.3f-%.3f; quoted median %.1f" % (*[f(s[use] * 1e6 / q) for f in (np.median, np.min, np.max)], np.median(q)))
    print("  residual sd / white sd per averaged point", np.round(np.median(res.std(axis=1) / sd), 3))
    iu = np.triu_indices(use.sum(), 1)
    r0 = np.corrcoef(res[use])
    print("  residual correlation mean %.3f neighbour %.3f" % (r0[iu].mean(), np.diag(r0, 1).mean()))
    truth, res = lib.ramp_truth(d)
    idx = np.stack([lib.block_index(d, 20, np.random.default_rng(k)) for k in range(3)])
    one = np.stack([lib.fit(d, truth + res[:, j], sd)[0] for j in idx])
    print("  fit_many against fit, ppm: %.1e" % (abs(one - lib.fit_many(d, truth, res, idx, sd)).max() * 1e6))
    base = lib.fit(d, truth, sd)[0]
    print("  bias of the refit on the noise-free curve, ppm: median %.1f sd %.1f" % (np.median(base[use]) * 1e6 - np.median(m[use]) * 1e6, (base - m)[use].std() * 1e6))
    for minutes in (0.5, 5, 15, 30, 60):
        B = lib.bootstrap(d, truth, res, sd, minutes, 3000, np.random.default_rng(1))[:, use] * 1e6
        C = np.cov(B.T)
        r = lib.corr(C)
        w = d.wl[use]; W = q**-2.0; x = w - np.average(w, weights=W)
        H = np.linalg.solve(np.stack([np.ones_like(x), x]) @ (W[:, None] * np.stack([np.ones_like(x), x], 1)), np.stack([np.ones_like(x), x]) * W)
        ev = np.linalg.eigvalsh(r)
        print("  %4.1f min: err/quoted %.3f, r mean %.3f neighbour %.3f, slope sd %.1f (diag %.1f), offset sd %.1f, eig %.3f-%.1f" % (minutes, np.median(np.sqrt(np.diag(C)) / q), r[iu].mean(), np.diag(r, 1).mean(), np.sqrt(H[1] @ C @ H[1]), np.sqrt((H[1] ** 2 * q**2).sum()), np.sqrt(H[0] @ C @ H[0]), ev[0], ev[-1]), flush=True)
