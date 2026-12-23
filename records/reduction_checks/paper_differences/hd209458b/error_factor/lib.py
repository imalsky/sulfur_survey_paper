"""Fast channel fits of Stage 4 light curves with Xue et al.'s trim: light curves binned to NB integrations (white
noise carried over), scatter fixed at the residual rms, posterior by emcee. Used only for ratios between recipes."""
import glob, sys
import numpy as np, batman, emcee
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl
import xarray as xr
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
LC = {
 "444xue": glob.glob(f"{P}/scratch/overnight/item2/s4/xue_sig9/S4_*/ap8_bg13/*LCData.h5")[0],
 "444prod": glob.glob(f"{P}/scratch/overnight/item2/s4/prod_sig9/S4_*/ap5_bg15/*LCData.h5")[0],
 "322ctrl": glob.glob(f"{P}/scratch/overnight/item2/s4_322/ctrl322/S4_*/ap9_bg14/*LCData.h5")[0],
 "322prod": glob.glob(f"{P}/data/inhouse_reductions/HD209458b_F322W2/nrcalong/Stage4_pub/S4_*/ap9_bg14/*LCData.h5")[0],
}
TRIM = {"4": 990, "3": 1176}
T0 = {"4": 59889.72649, "3": 59893.25125}
def load(key, extra=()):
    d = xr.open_dataset(LC[key]); f = d.data.values.copy(); e = d.err.values.copy()
    f[d.mask.values] = np.nan
    o = dict(t=d.time.values.copy(), f=f, e=e, lo=d.wave_low.values.copy(), hi=d.wave_hi.values.copy(), ld=d["exotic-ld_quad"].values.copy())
    for k in ("centroid_x", "centroid_y", "centroid_sx", "centroid_sy"):
        if k in d: o[k] = d[k].values.copy()
    d.close(); o["trim"] = TRIM[key[0]]; o["t0"] = T0[key[0]]; o["key"] = key
    return o
class Ch:
    def __init__(s, L, ch, nb=15, trim=None):
        tr = L["trim"] if trim is None else trim
        t = L["t"][tr:]; f = L["f"][ch][tr:]; g = np.isfinite(f)
        f = f / np.nanmedian(f); s.sm_photon = np.nanmedian(L["e"][ch][tr:]) / np.nanmedian(L["f"][ch][tr:])
        n = len(t) // nb * nb
        s.t = np.nanmean(np.where(g, t, np.nan)[:n].reshape(-1, nb), 1); s.y = np.nanmean(f[:n].reshape(-1, nb), 1)
        s.w = g[:n].reshape(-1, nb).sum(1); s.cad = np.median(np.diff(t)); s.nb = nb
        s.dec = {k: np.nanmean(np.where(g, L[k][tr:] - np.nanmean(L[k][tr:]), np.nan)[:n].reshape(-1, nb), 1) for k in L if k.startswith("centroid")}
        s.L, s.tl = L, s.t - s.t.mean(); s.dt = s.t - L["t"][tr]
        p = batman.TransitParams(); p.t0, p.per, p.a, p.inc, p.ecc, p.w = L["t0"], 3.52474859, 8.84, 86.74, 0., 90.
        p.rp, p.limb_dark, p.u = .12, "quadratic", list(L["ld"][ch]); s.p = p; s.u0 = np.array(L["ld"][ch])
        s.m = batman.TransitModel(p, s.t, supersample_factor=3, exp_time=nb * s.cad); s.law = "quadratic"
        r = f - np.interp(t, s.t, s.lin(s.design(s.tr()))[1]); s.sig1 = np.nanstd(r[g]); s.sm = s.sig1 / s.sm_photon
        s.sig = s.sig1 / np.sqrt(np.maximum(s.w, 1))
    def tr(s, rp=.12, u=None, a=8.84, inc=86.74, dt0=0.):
        p = s.p; p.rp, p.a, p.inc, p.t0 = rp, a, inc, s.L["t0"] + dt0; p.u = list(s.u0 if u is None else u)
        return s.m.light_curve(p)
    def design(s, T, cols=()):
        return np.stack([T, T * s.tl] + [T * c for c in cols], 1)
    def lin(s, A, sig=1.):
        c, *_ = np.linalg.lstsq(A / np.reshape(sig, (-1, 1)) if np.ndim(sig) else A, s.y / sig, rcond=None); return c, A @ c
