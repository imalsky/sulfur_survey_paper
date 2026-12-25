"""Does NIRSpec's depth fall along the ramp because the count rate droops? For each reading step: rate out of transit against the ramp mean, and depth against the full-ramp depth, before and after the linearity correction."""
import glob, json, re
import batman
import numpy as np
np.set_printoptions(linewidth=240, suppress=True, precision=2)
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
ALL = []
for v in ("WASP-107b_G395H", "HAT-P-1b"):
    for det in ("nrs1", "nrs2"):
        z = np.load(f"/scratch/imalsky/unknowns/nirspec/{v}_{det}.npz"); t, lit = z["t"].astype(float), z["lit"]
        o = json.load(open(R + v + "/orbit.json"))["detectors"][det]
        epf = open(sorted(glob.glob(R + v + "/" + det + "/Stage5_sci/**/S5_fit_par.epf", recursive=True))[0]).read()
        per = float(re.search(r"^per\s+(\S+)", epf, re.M).group(1))
        ecf = open(sorted(glob.glob(R + v + "/" + det + "/Stage5_sci/**/*.ecf", recursive=True))[0]).read(); m = re.search(r"^manual_clip\s+(\[\[.*?\]\])", ecf, re.M)
        keep = np.ones(len(t), bool)
        for a, b in (eval(m.group(1)) if m else []): keep[a:b] = False
        p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0_bmjd"], per, o["rp"], o["a_rs"], o["inc"], 0.0, 90.0
        p.limb_dark, p.u = "quadratic", [0.08, 0.15]
        s = (1 - batman.TransitModel(p, t).light_curve(p)) / o["rp"]**2; oot = keep & (s == 0)
        ng = z["lin"].shape[1]; X = np.column_stack([np.ones_like(t), t - t.mean(), -s])
        def dep(y):
            k = keep & np.isfinite(y)
            for _ in range(4):
                b = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; r = y - X @ b; k = keep & np.isfinite(y) & (abs(r) < 4.5 * 1.4826 * np.median(abs(r[k])))
            return b[2] / b[0], np.sqrt(np.linalg.inv(X[k].T @ X[k])[2, 2]) * r[k].std() / b[0]
        cols = np.flatnonzero(lit); flux = np.median(z["lin"][oot][:, :, cols], (0, 1)); med = np.array([np.median(flux[max(0, i - 20):i + 21]) for i in range(len(cols))])
        ok = (flux > 0.5 * med) & (flux < 1.6 * med); cols = cols[ok]
        print("==", v, det, "steps", ng, "peak level at the end of the ramp, DN: %.0f" % np.percentile(z["level"][-1][cols], 95))
        for kind in ("raw", "lin"):
            for box in ("", "core"):
                y = z[kind + box][:, :, cols].astype(float); w = y.sum(2); rate = np.median(w[oot], 0); rate = rate / rate[1:].mean()
                full = dep(w[:, 1:].sum(1)); d = np.array([dep(w[:, i]) for i in range(ng)]); q, e = d[:, 0] / full[0] - 1, d[:, 1] / full[0]
                g = np.arange(ng); f = lambda yy, ee: (lambda A: (lambda C, b: (b[1], C[1, 1]**.5))(np.linalg.inv((A / ee[:, None]**2).T @ A), np.linalg.lstsq(A / ee[:, None], yy / ee, rcond=None)[0]))(np.column_stack([np.ones(ng - 1), (g[1:] - g[1:].mean()) / (ng - 2)]))
                sr, sd = np.polyfit((g[1:] - g[1:].mean()) / (ng - 2), rate[1:], 1)[0], f(q[1:], e[1:])
                print("  %-3s %-4s rate change along the ramp %+.2f %%; depth change along the ramp %+.2f +- %.2f %%" % (kind, box or "box", 100 * sr, 100 * sd[0], 100 * sd[1]))
                if kind == "lin" and not box: print("      rate %   ", 100 * (rate - 1), "\n      depth %  ", 100 * q, "\n      +-       ", 100 * e)
        # by wavelength block
        for part in np.array_split(cols, 6):
            y = z["lin"][:, :, part].astype(float).sum(2); r = np.median(y[oot], 0); h = ng // 2; full = dep(y[:, 1:].sum(1))[0]
            a, b = dep(y[:, 1:h].sum(1)), dep(y[:, h:].sum(1)); rr = r[h:].mean() / r[1:h].mean() - 1
            yr = z["raw"][:, :, part].astype(float).sum(2); r2 = np.median(yr[oot], 0); a2, b2 = dep(yr[:, 1:h].sum(1)), dep(yr[:, h:].sum(1))
            fl = r.mean() / len(part) * ng
            print("     columns %4d-%4d, %6.0f DN per column: late/early rate %+.2f %% (raw %+.2f), depth %+.2f +- %.2f %% (raw %+.2f)" % (part[0], part[-1], fl, 100 * rr, 100 * (r2[h:].mean() / r2[1:h].mean() - 1), 100 * (b[0] - a[0]) / full, 100 * np.hypot(a[1], b[1]) / full, 100 * (b2[0] - a2[0]) / full))
            ALL.append((v, det, fl, rr, (b[0] - a[0]) / full, np.hypot(a[1], b[1]) / full))
A = np.array([a[2:] for a in ALL], float)
for nm, x in (("rate droop itself (nothing fitted)", A[:, 1]), ("nothing", 0 * A[:, 1])): print("depth change explained by", nm, "chi2 %.1f for %d" % ((((A[:, 2] - x) / A[:, 3])**2).sum(), len(A)))
k = (A[:, 1] * A[:, 2] / A[:, 3]**2).sum() / (A[:, 1]**2 / A[:, 3]**2).sum(); print("depth change = k x rate change: k = %.2f +- %.2f, chi2 %.1f" % (k, (A[:, 1]**2 / A[:, 3]**2).sum()**-.5, (((A[:, 2] - k * A[:, 1]) / A[:, 3])**2).sum()))
