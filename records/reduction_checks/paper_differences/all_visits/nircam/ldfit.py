"""Limb-darkening tests on the current Stage 4 pub light curves of the six F322W2 visits.
Fit per channel: batman quadratic transit (orbit and LD held, or q1,q2 free in [0,1]) x line in time (x ramp 1+r0 exp(-r1 t) for
HD189733b, r1 held at the orbit.json value), rp free. Usage: ldfit.py VISIT   -> out/ld_<VISIT>.npz and out/ld_<VISIT>_scen.csv"""
import sys, json, importlib.util, numpy as np, pandas as pd, batman
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C
from scipy.optimize import least_squares
from multiprocessing import Pool
RC = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks"
P = L.P


def q_to_u(q1, q2):
    s = np.sqrt(q1); return 2 * s * q2, s * (1 - 2 * q2)


def u_to_q(u1, u2):
    q1 = (u1 + u2) ** 2; return q1, u1 / (2 * (u1 + u2))


class Visit:
    def __init__(self, V):
        self.V = V; self.s = C.load_settings(V, "nrcalong"); self.per = self.s["period"]; self.top = L.topdir(V)
        self.lc = L.load(self.top); rec = json.load(open(f"{self.top}/orbit.json")); self.orb = L.orbit_of(rec)
        self.kept = L.driver_kept(self.s, self.top, self.lc["t"]); self.nch = len(self.lc["flux"])
        self.ramp = V.startswith("HD189733b")
        self.r1 = rec["detectors"]["nrcalong"]["baseline"]["r1"] if self.ramp else None
        self.u_ours = self.lc["ld"]

    def data(self, ch):
        lc = self.lc
        good = self.kept & ~lc["mask"][ch] & np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch]) & (lc["err"][ch] > 0)
        t = lc["t"][good]; sc = np.median(lc["flux"][ch][good])
        return t, lc["flux"][ch][good] / sc, lc["err"][ch][good] / sc

    def fit(self, ch, u=None, free=False, rp0=None, bounds_q=True):
        """returns dict rp, err (scaled), scat, chi2 (with held per-point errors, unscaled), n, q1,q2 (if free)"""
        t, f, e = self.data(ch)
        q = batman.TransitParams(); o = self.orb
        q.t0, q.per, q.a, q.inc, q.ecc, q.w = o["t0"], self.per, o["a"], o["inc"], 0., 90.
        u = self.u_ours[ch] if u is None else u
        q.rp, q.limb_dark, q.u = 0.12, "quadratic", [float(u[0]), float(u[1])]
        m = batman.TransitModel(q, t); x = t - t.mean(); tr = t - t[0]
        nlin = 3 + (1 if self.ramp else 0)

        def model(p):
            q.rp = p[0]
            if free == "u2":
                q.u = [float(u[0]), p[-1]]
            elif free:
                uu = q_to_u(p[-2], p[-1]); q.u = [uu[0], uu[1]]
            r = m.light_curve(q) * (p[1] + p[2] * x)
            if self.ramp: r = r * (1 + p[3] * np.exp(-self.r1 * tr))
            return r
        p0 = [rp0 if rp0 else 0.12, 1.0, 0.0] + ([3e-4] if self.ramp else [])
        lo = [0.01, 0.5, -1] + ([-0.1] if self.ramp else []); hi = [0.5, 1.5, 1] + ([0.1] if self.ramp else [])
        if free == "u2":
            p0 += [float(u[1])]; lo += [-1.]; hi += [2.]
        elif free:
            q1, q2 = u_to_q(*u); p0 += [min(max(q1, 0.01), 0.99), min(max(q2, 0.01), 0.99)]; lo += [0., 0.]; hi += [1., 1.]
        res = lambda p: (model(p) - f) / e
        sol = least_squares(res, p0, bounds=(lo, hi), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12)
        n = len(t); dof = n - len(p0); chi2 = 2 * sol.cost; scat = np.sqrt(chi2 / dof)
        J = sol.jac
        # error on rp from the Jacobian over the free (non-bound) parameters
        cov = np.linalg.pinv(J.T @ J)
        out = dict(ch=ch, rp=sol.x[0], err=scat * np.sqrt(cov[0, 0]), scat=scat, chi2=chi2, n=n, ndof=dof, x=sol.x)
        if free == 'u2': out.update(u2=sol.x[-1])
        elif free: out.update(q1=sol.x[-2], q2=sol.x[-1])
        return out

    def fit_all(self, U=None, free=False, rp0=None, procs=1):
        args = [(ch, None if U is None else U[ch], free, None if rp0 is None else rp0[ch]) for ch in range(self.nch)]
        return [self.fit(*a) for a in args]

    def frame(self, rows):
        df = pd.DataFrame([{k: r[k] for k in ("ch", "rp", "err", "scat", "chi2", "n")} for r in rows])
        df["err_lo"] = df.err; df["err_hi"] = df.err; df["scatter_mult"] = df.scat
        df["wave_low"] = self.lc["edges"][:, 0]; df["wave_hig"] = self.lc["edges"][:, 1]
        return df

    def bar(self, df): return L.bar(df, self.s)


def _imp(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); sys.modules[name] = m
    sys.path.insert(0, path.rsplit("/", 1)[0]); spec.loader.exec_module(m); return m


def theirs(V, vis):
    """u (nch,2) of the paper's stated LD, or None when the paper fits LD free (HD209458b)."""
    if V == "WASP-80b_F322W2": return _imp(f"{RC}/WASP-80b_checks/f322w2_slope/run_cases.py", "rc80").U_THEIRS
    if V == "GJ3470b_F322W2": return _imp(f"{RC}/GJ3470b_checks/f322w2_slope/run_cases.py", "rcgj").U_THEIRS
    if V == "WASP-107b_F322W2": return _imp(f"{RC}/WASP-107b_checks/f322w2_slope/run_cases.py", "rc107").U_THEIRS
    if V == "WASP-39b_F322W2":
        import h5py
        with h5py.File("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam/carter_lc/S4_wasp39b_ap0_bg0_LCData.h5") as h:
            rlo = h["wave_low"][()].astype(float); rld = h["exotic-ld_quad"][()].astype(float)
        idx = [int(np.argmin(np.abs(rlo - a))) for a in vis.lc["edges"][:, 0]]
        assert max(abs(rlo[idx] - vis.lc["edges"][:, 0])) < 2e-4
        return rld[idx]
    if V == "HD189733b_F322W2":  # Zhang: Stagger u1 fixed, u2 free
        d = pd.read_csv(f"{RC}/HD189733b_checks/f322w2_slope/logs/s2_ld.csv")
        assert len(d) == vis.nch and np.allclose(d.wave.values, vis.lc["edges"].mean(1), atol=1e-3)
        return d[["u1_stag", "u2_stag"]].values
    return None


def wline(w, d, e):
    """weighted line d = a + b (w-wm); b in ppm/um with error scaled by the scatter about the line (compare.py's recipe)"""
    wt = 1 / e ** 2; wm = np.sum(wt * w) / wt.sum(); x = w - wm
    X = np.column_stack([np.ones_like(x), x]); A = X.T @ (X * wt[:, None]); cov = np.linalg.inv(A)
    beta = cov @ (X.T @ (wt * d)); r = d - X @ beta; chi2 = np.sum(wt * r ** 2); dof = len(d) - 2
    return beta[1], np.sqrt(cov[1, 1]) * np.sqrt(max(chi2 / dof, 1e-12)), beta[0]


if __name__ == "__main__":
    V = sys.argv[1]; vis = Visit(V); w = vis.lc["edges"].mean(1)
    a = vis.fit_all(); dfa = vis.frame(a); ga = vis.bar(dfa)
    prod = json.load(open(f"{vis.top}/compare.json"))["groups"]["nrcalong"]
    print(V, "(a) mine: offset %.2f slope %.2f (%.2f sig) med %.3f ratio %.3f | compare.json offset %.2f slope %.2f (%.2f sig)" % (
        ga["offset_ppm"], ga["slope_ppm_per_um"], ga["slope_over_scaled_err"], ga["median_abs_resid_sigma"], ga["median_error_ratio_ours_over_published"],
        prod["offset_ppm"], prod["slope_ppm_per_um"], prod["slope_over_scaled_err"]), flush=True)
    rp_a = np.array([r["rp"] for r in a]); scat = np.array([r["scat"] for r in a])
    U = theirs(V, vis); res = dict(a=a)
    if U is not None:
        res["b"] = vis.fit_all(U=U, rp0=rp_a, free="u2" if V.startswith("HD189733b") else False)
    res["c"] = vis.fit_all(free=True, rp0=rp_a)
    out = {}
    for k, rows in res.items():
        df = vis.frame(rows); g = vis.bar(df)
        out[k] = dict(offset=g["offset_ppm"], slope=g["slope_ppm_per_um"], slope_sig=g["slope_over_scaled_err"], slope_err=g["slope_err_scaled_ppm_per_um"],
                      med=g["median_abs_resid_sigma"], ratio=g["median_error_ratio_ours_over_published"], chi2s=float(sum(r["chi2"] / s ** 2 for r, s in zip(rows, scat))))
        print(V, k, {kk: round(v, 3) for kk, v in out[k].items()}, flush=True)
        df.assign(d_ppm=df.rp ** 2 * 1e6).to_csv(f"out/ld_{V}_{k}.csv", index=False)
    json.dump(out, open(f"out/ld_{V}_scen.json", "w"), indent=1)
