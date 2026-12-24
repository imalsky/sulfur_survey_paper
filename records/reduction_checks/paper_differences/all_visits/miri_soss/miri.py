"""MIRI refits: least-squares copy of the production channel model WITHOUT the GP, ypos, ywidth terms (poly x expramp),
used only for differences between a control and a variant fit, added to the production (sampled) depths."""
import sys, glob, re, json, pathlib
import h5py, numpy as np, pandas as pd, batman
from scipy.optimize import least_squares
PAPER = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
sys.path.insert(0, str(PAPER / "scratch/frozen/dae2318f/code/reduction_pipeline"))
import reduce as R, compare as C
PPM = 1e6
LDLO, LDHI = -1.0, 2.0

def epf(path):
    out = {}
    for line in open(path):
        line = line.split("#")[0].strip()
        if not line: continue
        p = line.split()
        try: out[p[0]] = float(p[1])
        except ValueError: out[p[0]] = p[1]
    return out

def load(target, det="mirimage"):
    s = R.load_settings(target, det); top = R.topdir_of(target)
    s5 = sorted(glob.glob(str(top / det / "Stage5_pub/chunk00/S5_*/ap*")))[0]
    ep = epf(s5 + "/S5_fit_par.epf"); ecf = open(glob.glob(s5 + "/S5_*.ecf")[0]).read()
    clip = eval(re.search(r"^manual_clip\s+(\[\[.*?\]\])", ecf, re.M).group(1))
    with h5py.File(R.lc_file(top, det, "pub"), "r") as h:
        t, flux, err, ld = (np.asarray(h[k][:], float) for k in ("time", "data", "err", "exotic-ld_quad")); mask = np.asarray(h["mask"][:]) != 0
    edges = np.atleast_2d(np.loadtxt(top / det / "bins_pub.txt"))
    fits = C.fitted_rp(top, det, "pub", s["nwalkers"], s["nsteps"] - s["nburn"])
    orb = json.load(open(top / "orbit.json"))["detectors"][det]
    held = dict(t0=ep["time_offset"] + ep["t0"], per=ep["per"], a=ep["a"], inc=ep["inc"])
    return dict(s=s, top=top, ep=ep, clip=clip, t=t, flux=flux, err=err, ld=ld, mask=mask, edges=edges, fits=fits, held=held, orb=orb)

def fit_ch(V, ch, orbit=None, ld=None, cut=None, ramp=True, quad=False, free_ld=False):
    orbit = orbit or V["held"]; t = V["t"].copy()
    if np.nanmedian(t) < 1e4: t = t + V["ep"]["time_offset"]
    sel = np.ones(t.size, bool)
    clip = V["clip"] if cut is None else [[0, cut]]
    for a, b in clip: sel[a:b] = False
    f = V["flux"][ch]; e = V["err"][ch]
    g = sel & np.logical_not(V["mask"][ch]) & np.isfinite(f) & np.isfinite(e) & (e > 0)
    tt, ff, ee = t[g], f[g], e[g]; sc = np.median(ff); ff, ee = ff / sc, ee / sc
    first = tt[0]
    q = batman.TransitParams(); q.t0, q.per, q.a, q.inc, q.ecc, q.w = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"], 0.0, 90.0
    q.rp = 0.1; q.limb_dark = "quadratic"; u = (V["ld"][ch] if ld is None else ld[ch]); q.u = [float(u[0]), float(u[1])]
    m = batman.TransitModel(q, tt); x = tt - tt.mean(); ts = tt - first
    def mod(p):
        q.rp = p[0]
        if free_ld: q.u = [p[-2], p[-1]]
        s = p[1] + p[2] * x + (p[3] * x**2 if quad else 0.0)
        k = 4 if quad else 3
        if ramp: s = s * (1 + p[k] * np.exp(-p[k + 1] * ts))
        return m.light_curve(q) * s
    x0 = [float(V["fits"].loc[ch, "rp"]), 1.0, 0.0] + ([0.0] if quad else [])
    lo = [0.01, 0.5, -1.0] + ([-1.0] if quad else []); hi = [0.5, 1.5, 1.0] + ([1.0] if quad else [])
    if ramp: x0 += [1e-4, float(V["ep"]["r1"])]; lo += [-0.05, 5.0]; hi += [0.05, 100.0]
    if free_ld: x0 += [float(u[0]), float(u[1])]; lo += [LDLO, LDLO]; hi += [LDHI, LDHI]
    r = least_squares(lambda p: (ff - mod(p)) / ee, x0, bounds=(lo, hi), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12)
    cov = np.linalg.inv(r.jac.T @ r.jac) * np.sum(r.fun**2) / (len(ff) - len(x0))
    return dict(rp=r.x[0], depth=r.x[0]**2, err=2 * r.x[0] * np.sqrt(cov[0, 0]), n=len(ff), chi=np.sum(r.fun**2) / (len(ff) - len(x0)))

def run(V, **kw):
    return pd.DataFrame([fit_ch(V, ch, **kw) for ch in range(len(V["flux"]))])

def bar_from(V, rp, errlo=None, errhi=None):
    df = V["fits"].copy(); df["rp"] = rp
    if errlo is not None: df["err_lo"], df["err_hi"] = errlo, errhi
    return C.group_bar(df, V["s"]["detector"], str(PAPER / V["s"]["pub_file"]), V["s"]["fit_band_um"])

def summ(g):
    return "off %+7.1f slope %+7.1f (%.1f) ratio %.2f med %.2f >2 %.3f" % (g["offset_ppm"], g["slope_ppm_per_um"], g["slope_over_scaled_err"], g["median_error_ratio_ours_over_published"], g["median_abs_resid_sigma"], g["fraction_beyond_2sigma"])

def variant_bar(V, ctrl, var):
    """production rp shifted by the lsq change of depth (variant - control), as depth_offsets/miri does."""
    d = V["fits"]["rp"].to_numpy() ** 2 + (var["depth"].to_numpy() - ctrl["depth"].to_numpy())
    return bar_from(V, np.sqrt(d))
