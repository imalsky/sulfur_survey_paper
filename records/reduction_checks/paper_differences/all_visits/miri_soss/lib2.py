"""Refit our Stage 4 pub light curves by least squares with an orbit / limb-darkening override, and compare with
the pass-bar reference exactly as compare.py does. No ramp (SOSS and NIRCam style); MIRI uses lsq_ramp below."""
import sys, json, pathlib
import h5py, numpy as np, pandas as pd, batman
from scipy.optimize import least_squares
PAPER = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
sys.path.insert(0, str(PAPER / "scratch/frozen/dae2318f/code/reduction_pipeline"))
import reduce as R, compare as C, least_squares_fit as LSF
PPM = 1e6

def setup(target, det, root=None):
    s = R.load_settings(target, det); top = R.topdir_of(target)
    if root: top = top / root
    orbit = json.load(open(top / "orbit.json"))
    o = orbit["detectors"][det]
    with h5py.File(R.lc_file(top, det, "pub"), "r") as h:
        t, flux, err, ld = (np.asarray(h[k][:], dtype=float) for k in ("time", "data", "err", "exotic-ld_quad"))
        masked = np.asarray(h["mask"][:]) != 0
    edges = np.atleast_2d(np.loadtxt(top / det / "bins_pub.txt"))
    _, kept = R.removed_ranges(s, top, t)
    held = dict(t0=o["time_offset"] + (o["t0_bmjd"] - o["time_offset"]), per=s["period"], a=o["a_rs"], inc=o["inc"])
    return dict(s=s, top=top, o=o, t=t, flux=flux, err=err, ld=ld, masked=masked, edges=edges, kept=kept, held=held,
                steps=[t[e["first_integration"]] for e in s["tilt_events"]])

def fit(V, orbit=None, ld=None, trim_end=0, trim_start=0, quad=False, tmask=None):
    orbit = orbit or V["held"]; ld = V["ld"] if ld is None else ld
    t = V["t"]; sel = V["kept"].copy()
    if trim_start: sel &= t >= t[0] + trim_start
    if trim_end: sel &= t <= t[-1] - trim_end
    if tmask is not None: sel &= tmask
    rows = []
    for ch in range(len(V["flux"])):
        g = sel & np.logical_not(V["masked"][ch]) & np.isfinite(V["flux"][ch]) & np.isfinite(V["err"][ch]) & (V["err"][ch] > 0)
        rp, e, sc = LSF.fit_light_curve(t[g], V["flux"][ch][g], V["err"][ch][g], orbit, ld[ch], V["steps"])
        rows.append(dict(ch=ch, rp=rp, err_lo=e, err_hi=e, scatter_mult=sc))
    return pd.DataFrame(rows).assign(wave_low=V["edges"][:, 0], wave_hig=V["edges"][:, 1])

def bar(V, df):
    s = V["s"]
    g = C.group_bar(df, s["detector"], str(PAPER / s["pub_file"]), s["fit_band_um"])
    return g

def summ(g):
    return "off %+7.1f slope %+7.1f (%.1f) ratio %.2f med %.2f >2 %.3f chi2 %.2f" % (g["offset_ppm"], g["slope_ppm_per_um"], g["slope_over_scaled_err"], g["median_error_ratio_ours_over_published"], g["median_abs_resid_sigma"], g["fraction_beyond_2sigma"], g["chi2_per_dof_about_line"])

def fit2(V, orbit=None, ld=None, slope=True, quad=False, clip=(), trim_end=0, trim_start=0, ramp=False, extra_mask=None, per_bin_orbit=None):
    """General least-squares refit. ld: None (ours), array (n,2), or "free". clip: integration index ranges."""
    orbit = orbit or V["held"]; t = V["t"]; sel = V["kept"].copy()
    for a, b in clip: sel[a:b] = False
    if trim_start: sel &= t >= t[0] + trim_start
    if trim_end: sel &= t <= t[-1] - trim_end
    if extra_mask is not None: sel &= extra_mask
    rows = []; us = []
    for ch in range(len(V["flux"])):
        g = sel & np.logical_not(V["masked"][ch]) & np.isfinite(V["flux"][ch]) & np.isfinite(V["err"][ch]) & (V["err"][ch] > 0)
        tt, f, e = t[g], V["flux"][ch][g], V["err"][ch][g]
        sc = np.median(f); f = f / sc; e = e / sc
        free = isinstance(ld, str)
        u0 = V["ld"][ch] if ld is None else (None if free else ld[ch])
        orb = orbit if per_bin_orbit is None else per_bin_orbit[ch]
        q = batman.TransitParams(); q.t0, q.per, q.a, q.inc, q.ecc, q.w = orb["t0"], orb["per"], orb["a"], orb["inc"], 0.0, 90.0
        q.rp = 0.1; q.limb_dark = "quadratic"; q.u = [0.1, 0.2] if free else [float(x) for x in u0]
        m = batman.TransitModel(q, tt); x = tt - tt.mean()
        after = [tt >= ts for ts in V["steps"]]
        ns = len(after)
        def res(p):
            q.rp = p[0]
            if free: q.u = [p[-2], p[-1]]
            base = p[1] + (p[2] * x if slope else 0.0) + (p[3 + ns] * x**2 if quad else 0.0)
            mod = m.light_curve(q) * base
            for k in range(ns): mod = mod * np.where(after[k], 1 + p[3 + k], 1.0)
            if ramp: pass
            return (mod - f) / e
        x0 = [0.1, 1.0, 0.0] + [0.0] * ns + ([0.0] if quad else []) + ([0.1, 0.2] if free else [])
        lb = [0.0, -np.inf, -np.inf] + [-np.inf] * ns + ([-np.inf] if quad else []) + ([0.0, -1.0] if free else [])
        ub = [np.inf] * 3 + [np.inf] * ns + ([np.inf] if quad else []) + ([1.0, 1.0] if free else [])
        if not slope:
            # fix slope to zero by tight bounds
            lb[2], ub[2] = -1e-12, 1e-12; x0[2] = 0.0
        sol = least_squares(res, x0, bounds=(lb, ub), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12)
        J = sol.jac
        keep = [i for i in range(len(x0)) if lb[i] != ub[i] and not (not slope and i == 2)]
        Jk = J[:, keep]; sc2 = np.sqrt(2 * sol.cost / (tt.size - len(keep)))
        try: er = sc2 * np.sqrt(np.linalg.inv(Jk.T @ Jk)[0, 0])
        except Exception: er = np.nan
        rows.append(dict(ch=ch, rp=sol.x[0], err_lo=er, err_hi=er, scatter_mult=sc2)); us.append(sol.x[-2:] if free else u0)
    df = pd.DataFrame(rows).assign(wave_low=V["edges"][:, 0], wave_hig=V["edges"][:, 1])
    return df, np.array(us)
