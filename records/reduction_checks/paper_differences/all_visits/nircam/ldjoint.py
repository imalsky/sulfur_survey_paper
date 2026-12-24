"""(d): shared additive shift (du1, du2) of our LD, per visit and one for all six visits; exact chi2 (errors inflated by the (a) scatter).
Writes out/ld_d_summary.csv, out/ld_<V>_d_own.csv, out/ld_<V>_d_joint.csv"""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import ldfit as LF
from scipy.optimize import minimize
from multiprocessing import Pool
VS = ["WASP-80b_F322W2", "GJ3470b_F322W2", "WASP-107b_F322W2", "WASP-39b_F322W2", "HD209458b_F322W2", "HD189733b_F322W2"]
_cache = {}
def get(V):
    if V not in _cache:
        vis = LF.Visit(V); a = vis.fit_all(); _cache[V] = (vis, np.array([r["scat"] for r in a]), np.array([r["rp"] for r in a]))
    return _cache[V]
def chi2(args):
    V, d = args; vis, scat, rp_a = get(V)
    rows = vis.fit_all(U=vis.u_ours + np.array(d), rp0=rp_a); return sum(r["chi2"] / s ** 2 for r, s in zip(rows, scat))
def quad_opt(V):
    g = np.load(f"out/ldgrid_{V}.npz"); st = g["steps"]; X, Y = np.meshgrid(st, st, indexing="ij"); x, y, z = X.ravel(), Y.ravel(), g["G"].ravel()
    A = np.column_stack([np.ones_like(x), x, y, x * x, x * y, y * y]); c = np.linalg.lstsq(A, z, rcond=None)[0]
    H = np.array([[2 * c[3], c[4]], [c[4], 2 * c[5]]]); return np.linalg.solve(H, -c[1:3]), c
def final(V, d, tag):
    vis, scat, rp_a = get(V); rows = vis.fit_all(U=vis.u_ours + np.array(d), rp0=rp_a); df = vis.frame(rows); g = vis.bar(df)
    df.assign(d_ppm=df.rp ** 2 * 1e6).to_csv(f"out/ld_{V}_d_{tag}.csv", index=False)
    return dict(chi2=sum(r["chi2"] / s ** 2 for r, s in zip(rows, scat)), slope=g["slope_ppm_per_um"], slope_sig=g["slope_over_scaled_err"], slope_err=g["slope_err_scaled_ppm_per_um"],
                offset=g["offset_ppm"], med=g["median_abs_resid_sigma"], ratio=g["median_error_ratio_ours_over_published"])
def job_own(V):
    d0, _ = quad_opt(V); f = lambda d: chi2((V, d))
    r = minimize(f, d0, method="Nelder-Mead", options=dict(initial_simplex=np.array([d0, d0 + [0.01, 0], d0 + [0, 0.01]]), xatol=2e-3, fatol=0.5, maxiter=60))
    base = chi2((V, [0, 0])); out = final(V, r.x, "own"); out.update(du1=r.x[0], du2=r.x[1], chi2_0=base, nfev=r.nfev, quad_du=list(d0)); return V, out
if __name__ == "__main__":
    res = {}
    with Pool(3) as p:
        for V, o in p.imap_unordered(job_own, VS): res[V] = o; print(V, "own", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in o.items()}, flush=True)
        # joint: quadratic-surface start, Nelder-Mead on exact sum
        def fj(d): return sum(p.map(chi2, [(V, d) for V in VS]))
        d0 = np.array([sum(0 for _ in VS)] * 2, float)
        # start from the sum of the six grid quadratics
        Hs = np.zeros((2, 2)); bs = np.zeros(2)
        for V in VS:
            _, c = quad_opt(V); Hs += np.array([[2 * c[3], c[4]], [c[4], 2 * c[5]]]); bs += c[1:3]
        d0 = np.linalg.solve(Hs, -bs); print("joint quad start", d0, flush=True)
        r = minimize(fj, d0, method="Nelder-Mead", options=dict(initial_simplex=np.array([d0, d0 + [0.01, 0], d0 + [0, 0.01]]), xatol=2e-3, fatol=1.0, maxiter=40))
        dj = r.x; print("joint opt", dj, "nfev", r.nfev, flush=True)
        outs = p.starmap(final, [(V, dj, "joint") for V in VS])
    rows = []
    for V, oj in zip(VS, outs):
        o = res[V]
        rows.append(dict(visit=V, own_du1=o["du1"], own_du2=o["du2"], own_dchi2=o["chi2"] - o["chi2_0"], own_slope=o["slope"], own_slope_sig=o["slope_sig"], own_slope_err=o["slope_err"],
                         own_offset=o["offset"], own_med=o["med"], own_ratio=o["ratio"], chi2_0=o["chi2_0"],
                         joint_du1=dj[0], joint_du2=dj[1], joint_dchi2=oj["chi2"] - o["chi2_0"], joint_slope=oj["slope"], joint_slope_sig=oj["slope_sig"], joint_slope_err=oj["slope_err"],
                         joint_offset=oj["offset"], joint_med=oj["med"], joint_ratio=oj["ratio"]))
    pd.DataFrame(rows).to_csv("out/ld_d_summary.csv", index=False); print(pd.DataFrame(rows).round(3).T)
