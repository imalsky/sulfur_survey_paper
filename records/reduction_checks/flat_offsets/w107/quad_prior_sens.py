"""WASP-107b F444W, their whole recipe (orbit, ATLAS nl77 LD, clip [475,490), ypos, ywidth) with a quadratic time
term, fitted by least squares (a) free, as records/.../nircam/w107_f444w.py all_quad, and (b) with the epf's
Gaussian priors as penalty terms: c1, c2 ~ N(0, 0.01) (per day, per day^2 on time minus its mean), ypos N(0, 1),
ywidth N(0, 10), c0 N(1.007, 0.01) on flux divided by its median; errors first scaled so the free fit has reduced
chi2 1 (their scatter_mult). Reports per-bin c2 against the prior width and the offsets / shape test against the
published Eureka! spectrum."""
import sys
import numpy as np, pandas as pd
from scipy.optimize import least_squares
N = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/depth_offsets/nircam"
sys.path.insert(0, N)
import fitgen as G
T = "WASP-107b_F444W"
RAW = f"{G.PAPER}/records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults"
TH = {"t0": 59958.247242129, "per": 5.72148722, "a": 18.03280, "inc": 89.564, "ecc": 0.054, "w": -1.92}
lc = G.load(T) if len(sys.argv) < 2 or not sys.argv[1] else None
if lc is None:  # optional: a Stage 4 LCData file given on the command line
    import xarray as xr
    d = xr.open_dataset(sys.argv[1]); fl, er, mk = d.data.values.copy(), d.err.values.copy(), d.mask.values.copy()
    fl[mk] = np.nan; er[mk] = np.nan
    lc = {"t": d.time.values.copy(), "flux": fl, "err": er, "wave_low": d.wave_low.values.copy(), "y": d.centroid_y.values.copy(), "sy": d.centroid_sy.values.copy()}
bins = pd.read_csv(f"{N}/bins_{T}.csv")
z = pd.read_csv(f"{G.PAPER}/records/published_spectra/pass_bar_references/WASP-107b/F444W_Welbanks.csv")
keep = np.isin(np.round(z.wave_low, 4), np.round(lc["wave_low"], 4))
q = np.loadtxt(f"{RAW}/NIRCam_F444W_ECFs/LDCoeffs_ATLAS_F444W_nl77.txt")
u = np.column_stack(G.q_to_u(q[:, 0], q[:, 1]))[keep]
import os
WID = float(os.environ.get("C2W", "0.01"))
PRI = {"c0": (1.007, 0.01), "c1": (0, 0.01), "c2": (0, WID), "ypos": (0, 1), "ywidth": (0, 10)}
rows = []
for ch in range(len(lc["wave_low"])):
    out = {"ch": ch}
    for quad in (False, True):
        F = G.Fitter(lc, ch, u[ch], TH, [(475, 490)], ypos=True, ywidth=True, quad=quad)
        names = ["rp", "c0", "c1"] + (["c2"] if quad else []) + ["ypos", "ywidth"]
        v = F.fit(0.144)
        tag = "q" if quad else "l"
        out[f"d_{tag}"] = v["rp"]**2 * 1e6
        if quad:
            out["c2_free"] = v["c2"]
            s = np.sqrt(v["chi2"] / (v["n"] - len(names))) if os.environ.get("NOSCALE") is None else 1.0
            def res(x):
                p = dict(zip(names, x))
                r = (F.f - F.model(p)) / (F.e * s)
                return np.r_[r, [(p[k] - PRI[k][0]) / PRI[k][1] for k in names if k in PRI]]
            x0 = [v[k] for k in names]
            r = least_squares(res, x0, x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=20000)
            pp = dict(zip(names, r.x))
            out["d_qp"], out["c2_prior"] = pp["rp"]**2 * 1e6, pp["c2"]
            out["tspan"] = float(np.ptp(F.tl))
    rows.append(out)
t = pd.DataFrame(rows)
dp, w = bins.d_pub.values, 1 / (bins.e_pub.values**2 + bins.e_ours.values**2)
print(f"time span {t.tspan.iloc[0]:.3f} d; |c2| free: median {np.median(np.abs(t.c2_free)):.4f} (prior width 0.01); "
      f"with prior: median |c2| {np.median(np.abs(t.c2_prior)):.4f}")
for k in ("d_l", "d_q", "d_qp"):
    r = t[k].values - dp; m = np.sum(w * r) / np.sum(w); rr = r - m
    print(f"{k:5s}: offset vs published {m:+6.1f} +- {np.std(r, ddof=1)/np.sqrt(len(r)):.1f}; shape chi2 {np.sum(w*rr**2):6.1f}; "
          f"slope of residual {np.polyfit(bins.wave, r, 1, w=np.sqrt(w))[0]:+6.1f} ppm/um")
x, qd = dp - t.d_l.values, t.d_qp.values - t.d_l.values
A = np.vstack([np.ones_like(qd), qd]).T
c, *_ = np.linalg.lstsq(A * np.sqrt(w)[:, None], x * np.sqrt(w), rcond=None)
print(f"published - linear = a + f*(prior-quad - linear): a {c[0]:+.1f}, f {c[1]:+.3f} +- {np.sqrt(np.linalg.inv((A*w[:,None]).T@A)[1,1]):.3f}")
t.to_csv(sys.argv[2] if len(sys.argv) > 2 else "quad_prior.csv", index=False)
