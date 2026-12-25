"""Where the low blue end of F322W2 starts in detector columns: depth per 16-column block from Stage 3 spectra minus a reference (NIRISS for WASP-107b, the fit's model for the others)."""
import glob, json, re
import batman, h5py
import numpy as np, pandas as pd, xarray as xr
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
E = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/unknowns/evidence/"
edge = np.arange(32, 513, 16); mid = (edge[1:] + edge[:-1]) / 2
print("column  " + " ".join("%6d" % m for m in mid))
S = []
for v, ref in (("WASP-107b", None), ("WASP-80b", "wasp80b"), ("GJ3470b", "gj3470b"), ("HD189733b", "hd189733b"), ("HD209458b", "hd209458b")):
    V = v + "_F322W2"
    f = h5py.File(sorted(glob.glob(R + V + "/nrcalong/Stage3/*/ap9_bg14/*SpecData.h5"))[-1])
    y, x, w, t = f["optspec"][:].astype(float), f["x"][:], f["wave_1d"][:], f["time"][:].astype(float)
    d = xr.open_dataset(sorted(glob.glob(R + V + "/nrcalong/Stage4_sci/*/*/*LCData.h5"))[-1]); u, wch = d["exotic-ld_quad"].values, d.wavelength.values
    o = json.load(open(R + V + "/orbit.json"))["detectors"]["nrcalong"]
    per = float(re.search(r"^per\s+(\S+)", open(sorted(glob.glob(R + V + "/nrcalong/Stage5_sci/**/S5_fit_par.epf", recursive=True))[0]).read(), re.M).group(1))
    m = re.search(r"^manual_clip\s+(\[\[.*?\]\])", open(sorted(glob.glob(R + V + "/nrcalong/Stage5_sci/**/*.ecf", recursive=True))[0]).read(), re.M)
    keep = (t - t[0]) * 1440 > 30
    for a, b in (eval(m.group(1)) if m else []): keep[a:b] = False
    if ref is None:
        q = pd.read_csv(R + "WASP-107b_SOSS/spectrum/SOSS_ORDER1_R100.csv"); q = q[(q.wave > 2.3)]; rf = lambda l: np.interp(l, q.wave, q["rp/rs"]**2 * 1e6, right=np.nan)
    else:
        q = pd.read_csv(E + ref + "_fit.csv"); q = q[q.group == "F322W2"]; rf = lambda l: np.interp(l, (q.wl_lo_um + q.wl_hi_um) / 2, q.model_ppm + q.offset_ppm)
    out = []
    for a, b in zip(edge[:-1], edge[1:]):
        c = np.flatnonzero((x >= a) & (x < b)); lam = w[c].mean()
        yy = y[:, c] / np.nanmedian(y[:, c], 0); sc = 1.48 * np.nanmedian(abs(np.diff(yy, axis=0) - np.nanmedian(np.diff(yy, axis=0), 0)), 0)
        g = sc < 1.6 * np.median(sc); z = np.nanmean(y[:, c[g]], 1)
        p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0_bmjd"], per, o["rp"], o["a_rs"], o["inc"], 0.0, 90.0
        p.limb_dark, p.u = "quadratic", list(u[np.argmin(abs(wch - lam))]); s = (1 - batman.TransitModel(p, t).light_curve(p)) / o["rp"]**2
        X = np.column_stack([np.ones_like(t), t - t.mean(), -s]); k = keep & np.isfinite(z)
        for _ in range(4):
            h = np.linalg.lstsq(X[k], z[k], rcond=None)[0]; r = z - X @ h; k = keep & np.isfinite(z) & (abs(r) < 4.5 * 1.4826 * np.median(abs(r[k])))
        er = np.sqrt(np.linalg.inv(X[k].T @ X[k])[2, 2]) * r[k].std() / h[0] * 1e6; er = np.hypot(er, 0.004 * o["rp"]**2 * 1e6 / np.sqrt(g.sum()))
        out.append((1e6 * h[2] / h[0] - rf(lam), er))
    o1 = np.array(out); base = (mid > 240); w1 = o1[:, 1]**-2; k = base & np.isfinite(o1[:, 0]); o1[:, 0] -= (o1[k, 0] * w1[k]).sum() / w1[k].sum()
    print("%-9s" % v + " ".join("%6.0f" % a for a in o1[:, 0]) + "\n      +- " + " ".join("%6.0f" % a for a in o1[:, 1]))
    S.append(o1 / (o["rp"]**2 * 1e6) * 100)
S = np.array(S)
for nm, k in (("three cool stars", [0, 1, 2]), ("two bright ones", [3, 4])):
    ww = S[k, :, 1]**-2; ww = np.where(np.isfinite(S[k, :, 0]), ww, 0); print(nm, "%% of the depth\n         " + " ".join("%6.2f" % a for a in (np.nan_to_num(S[k, :, 0]) * ww).sum(0) / ww.sum(0)) + "\n      +- " + " ".join("%6.2f" % a for a in ww.sum(0)**-0.5))
