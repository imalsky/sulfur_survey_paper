"""HAT-P-12b: error ratio of ours to CASCADe (0.86) and TEATRO (0.89). One cause each, on the current light curves.
(a) CASCADe's systematics model: quadratic in time + trace row position + trace FWHM (linear); LD fixed (ours).
(b) TEATRO's error rule: max(posterior sd, quadrature of in- and out-of-transit residual rms / sqrt(N)) (Crouzet+ 2025 Sect 3.2.1).
"""
import sys, numpy as np, pandas as pd, h5py, batman
from scipy.optimize import least_squares
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L
from lib import R
from score import score, line
NOT = np.logical_not
t, det = "HAT-P-12b", "nrs1"
v = L.our_visit(t, det)
topdir = R.topdir_of(t)
with h5py.File(R.lc_file(topdir, det, "pub"), "r") as h:
    cy, csy = h["centroid_y"][()].astype(float), h["centroid_sy"][()].astype(float)
dec = [cy - np.nanmean(cy), csy - np.nanmean(csy)]
print("steps:", v["steps"], "n bins", len(v["lo"]), "median LS err ratio ours/pub (compare):", np.median(v["e_ours"] / v["e_pub"]))

def fit(k, quad, trace):
    good = np.isfinite(v["flux"][k]) & np.isfinite(v["err"][k]) & NOT(v["mask"][k]) & (v["err"][k] > 0)
    tt, f, e = v["time"][good], v["flux"][k][good], v["err"][k][good]
    med = np.median(f); f, e = f / med, e / med
    q = batman.TransitParams(); o = v["orbit"]
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = o["t0"], o["per"], o["a"], o["inc"], 0.0, 90.0
    q.rp, q.limb_dark, q.u = 0.1, "quadratic", list(v["ld"][k])
    m = batman.TransitModel(q, tt); tm = tt.mean(); x = tt - tm
    ds = [d[good] for d in dec] if trace else []
    nm = 3 + int(quad) + len(ds)
    def model(p):
        q.rp = p[0]; b = p[1] + p[2] * x + (p[3] * x**2 if quad else 0)
        lc = m.light_curve(q) * b
        for j, s in enumerate(ds): lc = lc * (1 + p[3 + int(quad) + j] * s)
        return lc
    x0 = [0.1, 1.0, 0.0] + [0.0] * (nm - 3)
    sol = least_squares(lambda p: (model(p) - f) / e, x0, x_scale="jac")
    chi = np.sum(sol.fun**2) / (len(f) - nm)
    cov = np.linalg.inv(sol.jac.T @ sol.jac) * chi
    rp = sol.x[0]; dep, derr = rp**2, 2 * rp * np.sqrt(cov[0, 0])
    res = f - model(sol.x)
    q.rp = rp; tr = m.light_curve(q) < 1.0
    sin, sout = np.std(res[tr]), np.std(res[NOT(tr)])
    alt = 2 * rp * np.sqrt(sin**2 / tr.sum() + sout**2 / NOT(tr).sum()) / 2 / rp  # flux-depth error of the in/out mean difference
    return dep, derr, alt, chi, np.std(res) / np.median(e)

rows = []
for k in range(len(v["lo"])):
    a = fit(k, False, False); b = fit(k, True, True); c = fit(k, True, False); d = fit(k, False, True)
    rows.append((*a, *b, c[1], d[1]))
r = np.array(rows)
dep_a, e_a, alt, chi_a, sc_a = r[:, 0], r[:, 1], r[:, 2], r[:, 3], r[:, 4]
dep_b, e_b = r[:, 5], r[:, 6]
e_q, e_t = r[:, 10], r[:, 11]
ep = v["e_pub"]
t1 = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec/h12_ref1.csv", index_col=0)
wave = v["wave"]; idx = [np.argmin(np.abs(t1.wave.to_numpy() - w)) for w in wave]
rpT = t1["rp/rs"].to_numpy()[idx]; eT = 2 * rpT * t1["rp/rs_err_low"].to_numpy()[idx]
print("nearest-centre match max |dwave| um:", np.abs(t1.wave.to_numpy()[idx] - wave).max())
print("median error ratios ours/CASCADe | ours/TEATRO:")
print(f"  base (line, fixed LD, LS)           : {np.median(e_a/ep):.3f} | {np.median(e_a/eT):.3f}   [compare's own 0.86 uses driver errors: {np.median(v['e_ours']/ep):.3f}]")
print(f"  (a) CASCADe model: quad + trace x2  : {np.median(e_b/ep):.3f} | {np.median(e_b/eT):.3f}   [error of (a) / base error: {np.median(e_b/e_a):.3f}]")
tmax = np.maximum(e_a, alt)
print(f"  split: quadratic only {np.median(e_q/e_a):.3f}x base (ratio to CASCADe {np.median(e_q/ep):.3f}); trace terms only {np.median(e_t/e_a):.3f}x base (ratio to CASCADe {np.median(e_t/ep):.3f})")
print(f"  (b) TEATRO rule max(post sd, resid-based): resid-based/ours {np.median(alt/e_a):.3f}; max/ours {np.median(tmax/e_a):.3f}; ratio to TEATRO {np.median(tmax/eT):.3f}; to CASCADe {np.median(tmax/ep):.3f}")
print(f"  rms(residual)/stated error median {np.median(sc_a):.3f}; reduced chi2 median {np.median(chi_a):.3f}")
print("  bar with (a):", line(score(t, det, v["lo"], v["hi"], dep_b, e_b)))
print("  bar with line baseline errors:", line(score(t, det, v["lo"], v["hi"], dep_a, e_a)))
