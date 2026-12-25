"""HD 209458b, F444W visit: the simultaneous 2.12 um light curve against the F444W one, at the dip 0.83-1.08 h after mid-transit."""
import json, sys
from pathlib import Path
import batman, h5py, numpy as np
from numpy import logical_not as no
from scipy.ndimage import median_filter
from scipy.optimize import least_squares
PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper"); sys.path.insert(0, str(PAPER / "code/reduction_pipeline"))
from reduce import channel_fit, lc_file, load_settings, removed_ranges  # noqa: E402
TOP, DET = PAPER / "data/inhouse_reductions/HD209458b_F444W", "nrcalong"
s = load_settings("HD209458b_F444W", DET); o = channel_fit(s, json.loads((TOP / "orbit.json").read_text())); t0 = o["time_offset"] + o["t0_rel"]
with h5py.File(lc_file(TOP, DET, "sci"), "r") as h: d = {k: np.asarray(h[k][:], float) for k in ("time", "flux_white", "err_white", "mask_white", "exotic-ld_quad_white")}
t = d["time"]; hr = (t - t0) * 24; kept = removed_ranges(s, TOP, t)[1]; long_ok = kept & (d["mask_white"] == 0) & np.isfinite(d["flux_white"])
q0 = np.load("/scratch/imalsky/unknowns/sw209/raw_lc.npz"); lc = {int(a): q0["cds"][:, i] for i, a in enumerate(q0["ap"])}
def model(t, rp, u):
    q = batman.TransitParams(); q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.rp, q.limb_dark, q.u = t0, s["period"], o["a_value"], o["inc_value"], 0.0, 90.0, rp, "quadratic", list(u); return batman.TransitModel(q, t).light_curve(q)
def fit(f, use, u=None):
    x = t - t.mean(); f = f / np.median(f[use]); g = lambda v: model(t, v[0], u if u is not None else v[3:5]) * (v[1] + v[2] * x)
    free = u is None; v0 = [0.1205, 1.0, 0.0] + ([0.1, 0.2] if free else []); df = np.diff(f[use]); e = 1.4826 * np.median(np.abs(df - np.median(df))) / np.sqrt(2)
    v = least_squares(lambda v: ((f - g(v)) / e)[use], v0, loss="soft_l1", x_scale=[1e-3, 1e-3, 1e-2] + ([.05, .05] if free else [])).x
    return (f / g(v) - 1) * model(t, v[0], v[3:5] if free else u) * 1e6, v, e * 1e6
win = (hr >= .83) & (hr < 1.08); W = 5 / 60; ed = np.arange(hr[long_ok].min(), hr.max(), W)
def binned(r, ok):
    b = []
    for a in ed:
        j = ok & (hr >= a) & (hr < a + W); b.append((a + W / 2, np.mean(r[j]), np.std(r[j]) / np.sqrt(j.sum())) if j.sum() > 10 else (a + W / 2, np.nan, np.nan))
    return np.array(b)
rl, vl, el = fit(d["flux_white"], long_ok & no(win), d["exotic-ld_quad_white"][0]); bl = binned(rl, long_ok)
print("F444W dip %.0f +- %.0f" % (rl[long_ok & win].mean(), rl[long_ok].std() / np.sqrt((long_ok & win).sum())))
for rad, f in lc.items():
    q = f / median_filter(f, 31) - 1; ok = kept & (np.abs(q) < 6 * 1.4826 * np.median(np.abs(q)))
    rs, v, e = fit(f, ok & no(win)); b = binned(rs, ok); j = ok & win; g = np.isfinite(b[:, 1] + bl[:, 1]); out = g & no((b[:, 0] > .78) & (b[:, 0] < 1.13))
    print(f"2.12 um r<{rad}: depth {v[0]**2*1e6:.0f}, u {v[3]:.2f} {v[4]:.2f}, noise {e:.0f} ppm, used {ok.sum()}; dip window {rs[j].mean():+.0f} +- {rs[ok].std()/np.sqrt(j.sum()):.0f} ppm; 5 min rms {np.nanstd(b[:,1]):.0f} (white {np.nanmean(b[:,2]):.0f}); correlation with F444W bins: all {np.corrcoef(b[g,1], bl[g,1])[0,1]:+.2f}, without the dip {np.corrcoef(b[out,1], bl[out,1])[0,1]:+.2f}")
    if rad == 28:
        k = (b[:, 0] > -.3) & (b[:, 0] < 1.8); print("   h : 2.12 um | F444W"); print("\n".join(f"   {x[0]:+.2f}: {x[1]:+5.0f} ({x[2]:.0f}) | {y[1]:+5.0f} ({y[2]:.0f})" for x, y in zip(b[k], bl[k])))
        np.savez(PAPER / "records/reduction_checks/unexplained_features/f444w_dip/hd209_sw_raw.npz", short=b, long=bl, hr=hr, rs=rs, rl=rl, ok=ok, long_ok=long_ok)

    if rad == 28:
        for wid in (0.25,):
            a0 = np.arange(-4.4, 2.9, 0.05); A = np.array([[rs[ok & (hr >= a) & (hr < a + wid)].mean(), rl[long_ok & (hr >= a) & (hr < a + wid)].mean()] for a in a0]); far = np.abs(a0 - .83) > .3; print("15 min windows elsewhere: scatter 2.12 um %.0f, F444W %.0f ppm, correlation %.2f; at the dip %s" % (A[far, 0].std(), A[far, 1].std(), np.corrcoef(A[far].T)[0, 1], A[np.argmin(abs(a0 - .83))].round()))
