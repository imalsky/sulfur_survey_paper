"""The 2.86 and 2.89 um bins with and without our mask of noisy columns, on six F322W2 visits."""
import glob, json, re
import batman, h5py
import numpy as np, xarray as xr
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
for v in ("WASP-107b", "WASP-80b", "GJ3470b", "HD189733b", "HD209458b", "WASP-39b"):
    V = v + "_F322W2"
    f = h5py.File(sorted(glob.glob(R + V + "/nrcalong/Stage3/*/ap9_bg14/*SpecData.h5"))[-1])
    y, x, w, t = f["optspec"][:].astype(float), f["x"][:].astype(int), f["wave_1d"][:], f["time"][:].astype(float)
    d = xr.open_dataset(sorted(glob.glob(R + V + "/nrcalong/Stage4_sci/*/*/*LCData.h5"))[-1])
    u, lo, hi = d["exotic-ld_quad"].values, d.wave_low.values, d.wave_hi.values
    log = "".join(open(q).read() for q in glob.glob(R + V + "/nrcalong/Stage4_sci/**/*.log", recursive=True))
    bad = set(int(float(q)) for q in re.findall(r"Masking detector pixel column\s+([\d.]+)", log))
    o = json.load(open(R + V + "/orbit.json"))["detectors"]["nrcalong"]
    per = float(re.search(r"^per\s+(\S+)", open(sorted(glob.glob(R + V + "/nrcalong/Stage5_sci/**/S5_fit_par.epf", recursive=True))[0]).read(), re.M).group(1))
    m = re.search(r"^manual_clip\s+(\[\[.*?\]\])", open(sorted(glob.glob(R + V + "/nrcalong/Stage5_sci/**/*.ecf", recursive=True))[0]).read(), re.M)
    keep = (t - t[0]) * 1440 > 30
    for a, b in (eval(m.group(1)) if m else []):
        keep[a:b] = False

    def dep(z, j):
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0_bmjd"], per, o["rp"], o["a_rs"], o["inc"], 0.0, 90.0
        p.limb_dark, p.u = "quadratic", list(u[j])
        s = (1 - batman.TransitModel(p, t).light_curve(p)) / o["rp"] ** 2
        X = np.column_stack([np.ones_like(t), t - t.mean(), -s])
        k = keep & np.isfinite(z)
        z = z / np.nanmedian(z)
        for _ in range(4):
            h = np.linalg.lstsq(X[k], z[k], rcond=None)[0]
            r = z - X @ h
            k = keep & np.isfinite(z) & (abs(r) < 4.5 * 1.4826 * np.median(abs(r[k])))
        return 1e6 * h[2] / h[0], 1e6 * np.sqrt(np.linalg.inv(X[k].T @ X[k])[2, 2]) * r[k].std() / h[0]

    good = np.array([q not in bad for q in x])
    noisy = np.logical_not(good)
    res, al = [], []
    for j in range(47):
        k = (w >= lo[j]) & (w < hi[j])
        a, b = dep(np.nanmean(y[:, k & good], 1), j), dep(np.nanmean(y[:, k], 1), j)
        al.append(b[0] - a[0])
        if 13 <= j <= 18:
            c = dep(np.nanmean(y[:, k & noisy], 1), j) if (k & noisy).any() else (np.nan, np.nan)
            res.append("%.2f: %d of %d masked, masked minus kept %+.0f+-%.0f, all minus kept %+.0f" % ((lo[j] + hi[j]) / 2, (k & noisy).sum(), k.sum(), c[0] - a[0], np.hypot(a[1], c[1]), al[-1]))
    print(v, len(bad), "columns masked\n   " + "\n   ".join(res) + "\n   all minus kept, 47 bins: mean %+.0f, scatter %.0f" % (np.mean(al), np.std(al)))
