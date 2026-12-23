"""Tables of the changes: orbit (per visit, per planet), position terms, limb-darkening transfer, distance from the published spectra."""
import glob, json, os
import numpy as np, pandas as pd
D = os.path.dirname(os.path.abspath(__file__)); P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
def line(x, y, e):
    g = np.isfinite(y); x, y, w = x[g], y[g], 1 / e[g] ** 2
    m = (w * y).sum() / w.sum(); A = np.stack([np.ones_like(x), x - (w * x).sum() / w.sum()], 1)
    N = np.linalg.inv(A.T @ (A * w[:, None])); b = N @ (A.T @ (w * y)); r = y - A @ b
    return m, b[1], np.sqrt(N[1, 1] * (w * r * r).sum() / max(1, len(x) - 2)), np.sqrt((w * (y - m) ** 2).sum() / w.sum())
O, Q, L, B = [], [], [], []
for f in sorted(glob.glob(D + "/out/*.npz")):
    z = np.load(f); pl = os.path.basename(f)[:-4]; keys = list(dict.fromkeys(tuple(k.split("|")[:2]) for k in z.files))
    for v, d in keys:
        g = lambda k: z[f"{v}|{d}|{k}"]
        x, e = (g("wl_lo") + g("wl_hi")) / 2, g("perr"); s0 = np.sqrt(1 / (1 / e**2).sum())
        r = dict(planet=pl, visit=v, det=d, bin_err=np.median(e), slope_err_of_spectrum=1 / np.sqrt(((x - (x / e**2).sum() / (1 / e**2).sum()) ** 2 / e**2).sum()))
        for t in ("visit", "all"):
            m, s, se, rm = line(x, g(t) - g("base"), e); r.update({f"{t}_mean": m, f"{t}_slope": s, f"{t}_slope_e": se, f"{t}_rms": rm})
        r.update({k: float(g(k)) for k in ("orbit_err_own", "orbit_err_visit", "orbit_err_all", "beta")})
        o = json.load(open(P + v + "/compare.json"))["groups"].get(d, {}); r["off_pub"], r["slope_pub"], r["slope_pub_e"] = o.get("offset_ppm", np.nan), o.get("slope_ppm_per_um", np.nan), o.get("slope_err_scaled_ppm_per_um", np.nan)
        O.append(r)
        if f"{v}|{d}|pos" in z.files:
            m, s, se, rm = line(x, g("pos") - g("base"), e); m2, s2, _, r2 = line(x, g("pos2") - g("base"), e)
            n = g("n"); dB = n * np.log(g("pos_chi") / g("bchi")) + 2 * np.log(n); po = g("pos_orbit")
            Q.append(dict(visit=v, det=d, bin_err=np.median(e), held_mean=m, held_slope=s, held_slope_e=se, held_rms=rm, free_mean=m2, free_slope=s2, free_rms=r2, exp_rms=np.sqrt(np.nanmedian(np.clip(g("pos_err") ** 2 - g("berr") ** 2, 0, None))),
                          scatter_pct=100 * (np.sqrt(np.median(g("pos_chi") / g("bchi"))) - 1), err_pct=100 * (np.median(g("pos_err") / g("berr")) - 1), dBIC_med=np.median(dB), n_bins=len(dB), n_prefer=int((dB < 0).sum()), n_strong=int((dB < -6).sum()), dBIC_sum=dB.sum(), white_dBIC=po[2] + 2 * np.log(po[3])))
        if f"{v}|{d}|ldt_own" in z.files:
            q = dict(visit=v, det=d)
            for t in ("own", "visit", "all"):
                m, s, se, rm = line(x, g("ldt_" + t), e); q.update({t + "_mean": m, t + "_slope": s, t + "_rms": rm})
            L.append(q)
pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200)
for n, t in (("orbit", O), ("position", Q), ("ldtransfer", L)):
    t = pd.DataFrame(t); t.to_csv(f"{D}/out/table_{n}.csv", index=False); print("==", n); print(t.round(1).to_string())
