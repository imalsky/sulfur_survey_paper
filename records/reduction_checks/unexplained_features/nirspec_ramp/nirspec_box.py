"""NIRSpec: depth from the first half of the ramp minus the second half, with the optimal (profile-weighted) extraction the pipeline uses and with the plain box sum of the same images."""
import glob, json, re
import batman
import numpy as np
np.set_printoptions(linewidth=240, suppress=True, precision=0)
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"; T = "/scratch/imalsky/w107_nrs1_charge/"
tot = {}
for v, det, a in (("WASP-107b_G395H", "nrs1", "out/%s_hw4_spec.npz"), ("WASP-107b_G395H", "nrs1", "out/%s_hw6_spec.npz"), ("WASP-107b_G395H", "nrs2", "out2/WASP-107b_nrs2_%s_hw4_spec.npz"), ("HAT-P-1b", "nrs1", "out2/HAT-P-1b_nrs1_%s_hw4_spec.npz"), ("HAT-P-1b", "nrs2", "out2/HAT-P-1b_nrs2_%s_hw4_spec.npz")):
    z = {k: np.load(T + a % k) for k in ("early", "late", "all")}
    t = z["all"]["time"].astype(float); x, w = z["all"]["x"], z["all"]["wave"]
    o = json.load(open(R + v + "/orbit.json"))["detectors"][det]
    per = float(re.search(r"^per\s+(\S+)", open(sorted(glob.glob(R + v + "/" + det + "/Stage5_sci/**/S5_fit_par.epf", recursive=True))[0]).read(), re.M).group(1))
    m = re.search(r"^manual_clip\s+(\[\[.*?\]\])", open(sorted(glob.glob(R + v + "/" + det + "/Stage5_sci/**/*.ecf", recursive=True))[0]).read(), re.M)
    keep = np.ones(len(t), bool)
    for q, b in (eval(m.group(1)) if m else []): keep[q:b] = False
    p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0_bmjd"], per, o["rp"], o["a_rs"], o["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", [0.08, 0.15]; s = (1 - batman.TransitModel(p, t).light_curve(p)) / o["rp"]**2
    X = np.column_stack([np.ones_like(t), t - t.mean(), -s])
    def series(kind, arm, c):
        y = z[arm][kind][:, c].astype(float); med = np.nanmedian(y, 0); y = y / med; d = y - np.nanmedian(y, 1)[:, None]; sg = 1.48 * np.nanmedian(abs(d), 0)
        y = np.where(abs(d) > 6 * sg, np.nan, y); return np.nansum(y * med, 1) / np.nansum(np.isfinite(y) * med, 1)
    def dep(y):
        k = keep & np.isfinite(y)
        for _ in range(4):
            b = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; r = y - X @ b; k = keep & np.isfinite(y) & (abs(r) < 4.5 * 1.4826 * np.median(abs(r[k])))
        return 1e6 * b[2] / b[0], 1e6 * np.sqrt(np.linalg.inv(X[k].T @ X[k])[2, 2]) * r[k].std() / b[0]
    edges = np.arange(2.8, 3.7, 0.15) if det == "nrs1" else np.arange(3.85, 5.0, 0.2)
    print("==", v, det, a.split("/")[-1])
    for kind in ("optspec", "stdspec"):
        E, L, F, er = [], [], [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            c = np.flatnonzero((w >= lo) & (w < hi)); fl = np.nanmedian(z["all"][kind][:, c], 0); c = c[(fl > 0.3 * np.nanmedian(fl))]
            e, l = dep(series(kind, "early", c)), dep(series(kind, "late", c)); E.append(e[0] - l[0]); er.append(np.hypot(e[1], l[1])); F.append(dep(series(kind, "all", c))[0])
        E, er, F = map(np.array, (E, er, F)); wt = er**-2.0
        print("  %-8s early - late per bin %s +- %s; mean %+.0f +- %.0f ppm" % (kind, E, er, (E * wt).sum() / wt.sum(), wt.sum()**-0.5)); tot[kind] = F
    print("  full ramp, box minus optimal", tot["stdspec"] - tot["optspec"], " mean %+.0f" % (tot["stdspec"] - tot["optspec"]).mean())
