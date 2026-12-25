"""Blue-end contrast of NIRCam F322W2 per reading step: depth in columns 57-186 (2.45-2.58 um) minus columns 240-460 (2.63-2.84 um), from the ratio of the two sums, which takes out noise common to the amplifier."""
import glob, json, re, sys
import batman
import h5py
import numpy as np
import xarray as xr
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
for v in ("WASP-107b", "WASP-80b", "GJ3470b", "HD189733b", "HD209458b"):
    V = v + "_F322W2"
    z = np.load(f"/scratch/imalsky/unknowns/nircam/{V}.npz")
    o = json.load(open(R + V + "/orbit.json"))["detectors"]["nrcalong"]
    d = xr.open_dataset(sorted(glob.glob(R + V + "/nrcalong/Stage4_sci/*/*/*LCData.h5"))[-1])
    u, wch = d["exotic-ld_quad"].values, d.wavelength.values
    t = z["t"].astype(float)
    per = float(re.search(r"^per\s+(\S+)", open(sorted(glob.glob(R + V + "/nrcalong/Stage5_sci/**/S5_fit_par.epf", recursive=True))[0]).read(), re.M).group(1))
    m = re.search(r"^manual_clip\s+(\[\[.*?\]\])", open(sorted(glob.glob(R + V + "/nrcalong/Stage5_sci/**/*.ecf", recursive=True))[0]).read(), re.M)
    keep = (t - t[0]) * 1440 > 30
    for a, b in (eval(m.group(1)) if m else []): keep[a:b] = False
    def tr(lam):
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0_bmjd"], per, o["rp"], o["a_rs"], o["inc"], 0.0, 90.0
        p.limb_dark, p.u = "quadratic", list(u[abs(wch - lam) < 0.06].mean(0))
        return batman.TransitModel(p, t).light_curve(p)
    ta, tb = tr(2.52), tr(2.74)
    out = []
    for name in ("ap", "core"):
        ap = z[name].astype(float); ng = ap.shape[1]
        def con(g, a=(57, 187), b=(240, 460)):
            r = ap[:, g][:, :, a[0]:a[1]].sum((1, 2)) / ap[:, g][:, :, b[0]:b[1]].sum((1, 2))
            y = r / np.nanmedian(r) / (ta / tb)
            X = np.column_stack([np.ones_like(t), t - t.mean(), -(1 - tb) / o["rp"]**2])
            k = keep & np.isfinite(y)
            for _ in range(4):
                c = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; q = y - X @ c; k = keep & (abs(q) < 4.5 * 1.4826 * np.median(abs(q[k])))
            # red noise: 10-minute blocks
            H = np.linalg.inv(X[k].T @ X[k]) @ X[k].T; blk = np.floor((t[k] - t[0]) * 144).astype(int); h = H[2] * q[k]
            e = np.sqrt((np.bincount(blk, h)**2).sum())
            return 1e6 * c[2] / c[0], 1e6 * e, np.median(ap[:, g][:, :, a[0]:a[1]].sum((1, 2))) / len(g) / (a[1] - a[0]), np.median(ap[:, g][:, :, b[0]:b[1]].sum((1, 2))) / len(g) / (b[1] - b[0])
        L = [("all", list(range(ng)))] + [("step %d" % i, [i]) for i in range(min(ng, 12))]
        print(v, name, "steps", ng, " DN per step per column blue %.0f mid %.0f" % con(L[0][1])[2:])
        print("    ", "; ".join("%s %+.0f+-%.0f" % ((n,) + con(g)[:2]) for n, g in L))
