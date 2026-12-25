"""Blue-end contrast of F322W2 (first five bins minus bins 8-15) with limb darkening from the star model and with its strength left free in each band; and the light-curve residual shape."""
import glob, json, re
import batman
import numpy as np, xarray as xr
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
for v in ("WASP-107b", "WASP-80b", "GJ3470b", "HD189733b", "HD209458b", "WASP-39b"):
    V = v + "_F322W2"
    d = xr.open_dataset(sorted(glob.glob(R + V + "/nrcalong/Stage4_sci/*/*/*LCData.h5"))[-1])
    o = json.load(open(R + V + "/orbit.json"))["detectors"]["nrcalong"]
    per = float(re.search(r"^per\s+(\S+)", open(sorted(glob.glob(R + V + "/nrcalong/Stage5_sci/**/S5_fit_par.epf", recursive=True))[0]).read(), re.M).group(1))
    m = re.search(r"^manual_clip\s+(\[\[.*?\]\])", open(sorted(glob.glob(R + V + "/nrcalong/Stage5_sci/**/*.ecf", recursive=True))[0]).read(), re.M)
    t, u = d.time.values.astype(float), d["exotic-ld_quad"].values
    F, M = d.data.values.astype(float), d.mask.values.astype(bool); F = np.where(M, np.nan, F)
    keep = np.ones(len(t), bool)
    for a, b in (eval(m.group(1)) if m else []): keep[a:b] = False
    if (t[0] - t[0]) == 0 and len(t) and (np.isfinite(F).all(0)).sum() == 0: pass
    f = F / np.nanmedian(F, 1)[:, None]
    A, B = np.nanmean(f[:5], 0), np.nanmean(f[7:15], 0)
    def model(rp, uu):
        p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0_bmjd"], per, rp, o["a_rs"], o["inc"], 0.0, 90.0
        p.limb_dark, p.u = "quadratic", list(uu); return batman.TransitModel(p, t).light_curve(p)
    def fit(y, u0, free, ratio=None):
        rp, uu = o["rp"], np.array(u0, float); k = keep & np.isfinite(y)
        for _ in range(6):
            tr = model(rp, uu); X = [tr, tr * (t - t.mean()), (model(rp + 1e-3, uu) - tr) / 1e-3]
            if free: X.append((model(rp, uu + [0.01, 0.0]) - tr) / 0.01)
            if free > 1: X.append((model(rp, uu + [0.0, 0.01]) - tr) / 0.01)
            X = np.array(X).T; b = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; r = y - X @ b; s = 1.4826 * np.median(abs(r[k])); k = keep & np.isfinite(y) & (abs(r) < 4.5 * s)
            rp += b[2] / b[0]; uu[:free] += b[3:3 + free] / b[0]
        H = np.linalg.inv(X[k].T @ X[k]) @ X[k].T; blk = np.floor((t[k] - t[0]) * 144).astype(int)
        q = lambda i, rr: np.bincount(blk, H[i] * rr)
        return rp**2 * 1e6, uu, k, H, r, blk
    out = []
    for free in (0, 1, 2):
        a, b = fit(A, u[:5].mean(0), free), fit(B, u[7:15].mean(0), free)
        k = a[2] & b[2]
        def inf(z):
            h = np.zeros(len(t)); h[z[2]] = z[3][2] * z[4][z[2]]; return h * 2 * o["rp"] * 1e6
        dif = inf(a) - inf(b); bl = np.floor((t - t[0]) * 144).astype(int); e = np.sqrt((np.bincount(bl, dif)**2).sum())
        out.append("free %d: %.0f - %.0f = %+.0f +- %.0f, u1+u2 blue %.3f (model %.3f) mid %.3f (%.3f)" % (free, a[0], b[0], a[0] - b[0], e, a[1].sum(), u[:5].mean(0).sum(), b[1].sum(), u[7:15].mean(0).sum()))
    print(v, "impact %.2f" % (o["a_rs"] * np.cos(np.radians(o["inc"]))), "\n    " + "\n    ".join(out))
