"""HD 209458b F444W: the dip inside the transit. Where and how large, which channels hold it, what the trace and the
background do then, and what leaving it out changes in the depths, the errors and the error ratio against Xue et al. 2024."""
import json
import sys
from pathlib import Path

import batman
import h5py
import numpy as np

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
sys.path.insert(0, str(PAPER / "code/reduction_pipeline"))
import least_squares_fit as lsf  # noqa: E402
from compare import group_bar  # noqa: E402
from reduce import channel_fit, lc_file, load_settings, removed_ranges  # noqa: E402

TOP, DET = PAPER / "data/inhouse_reductions/HD209458b_F444W", "nrcalong"
s = load_settings("HD209458b_F444W", DET)
orbit = json.loads((TOP / "orbit.json").read_text())
o = channel_fit(s, orbit)
t0 = o["time_offset"] + o["t0_rel"]


def read(variant):
    with h5py.File(lc_file(TOP, DET, variant), "r") as h:
        return {k: np.asarray(h[k][:], float) for k in ("time", "data", "err", "mask", "flux_white", "err_white", "mask_white", "exotic-ld_quad", "exotic-ld_quad_white", "centroid_y", "centroid_sy", "skylev_white")}


def model(t, rp, u):
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.rp, q.limb_dark, q.u = t0, s["period"], o["a_value"], o["inc_value"], 0.0, 90.0, rp, "quadratic", list(u)
    return batman.TransitModel(q, t).light_curve(q)


def residual(t, f, e, u, use):
    """Residual (ppm) of a fit of Rp/R*, level and slope to the points in use, by Gauss-Newton."""
    x = t - t.mean(); p = np.array([0.1205, np.median(f[use][:300]), 0.0])
    for _ in range(12):
        m = model(t, p[0], u); base = p[1] + p[2] * x
        J = np.c_[(model(t, p[0] + 1e-5, u) - m) / 1e-5 * base, m, m * x]
        step = np.linalg.lstsq(J[use] / e[use, None], (f - m * base)[use] / e[use], rcond=None)[0]
        p += step
    m = model(t, p[0], u); base = p[1] + p[2] * x
    return (f / base - m) * 1e6, p


d = read("sci"); t = d["time"]; kept = removed_ranges(s, TOP, t)[1]
hr = (t - t0) * 24
f, e = d["flux_white"], d["err_white"]
good = kept & (d["mask_white"] == 0) & np.isfinite(f)
r, p = residual(t, f, e, d["exotic-ld_quad_white"][0], good)
print(f"white: Rp/R* {p[0]:.5f}, orbit.json {orbit['detectors'][DET]['rp']:.5f}, residual rms per integration {r[good].std():.0f} ppm")
W = 5 / 60
edges = np.arange(hr[good].min(), hr.max(), W)
print("white residual in 5 min bins: hours from mid-transit, ppm +- scatter/sqrt(n)")
val = []
for a in edges:
    j = good & (hr >= a) & (hr < a + W)
    if j.sum() > 10: val.append((a + W / 2, r[j].mean(), r[j].std() / np.sqrt(j.sum())))
val = np.array(val); print(" ".join(f"{a:+.2f}:{b:+.0f}({c:.0f})" for a, b, c in val))
print(f"rms of 5 min bins {val[:,1].std():.0f} ppm, expected {val[:,2].mean():.0f}")
best = []
for wid in (0.15, 0.2, 0.25, 0.3, 0.4):
    for a in np.arange(hr[good].min(), hr[good].max() - wid, 0.02):
        j = good & (hr >= a) & (hr < a + wid)
        if j.sum() > 20: best.append((r[j].mean() / (r[good].std() / np.sqrt(j.sum())), a, wid, r[j].mean()))
best.sort(key=lambda x: -abs(x[0])); seen = []
print("strongest windows (sigma of white noise, start h, width h, ppm)")
for b in best:
    if all(abs(b[1] - q[1]) > 0.3 for q in seen): seen.append(b); print("   %+.1f  %+.2f  %.2f  %+.0f" % b)
    if len(seen) == 6: break
_, a, wid, _ = seen[0]
win = (hr >= a) & (hr < a + wid)
near = good & (hr >= a - 0.4) & (hr < a + wid + 0.4) & np.logical_not(win)
print("window", round(a, 2), round(a + wid, 2), "h; ingress to egress +-", 1.55)
for k in ("centroid_y", "centroid_sy", "skylev_white"):
    v = d[k]; n = v[near].std()
    print(f"{k}: in window less beside it {np.nanmean(v[win & good]) - np.nanmean(v[near]):+.5f}, scatter {np.nanstd(v[near]):.5f}, error {np.nanstd(v[near]) / np.sqrt(win.sum()):.5f}, median level {np.nanmedian(v):.4f}")
y = d["centroid_y"]; sy = d["centroid_sy"]; far = good & (np.abs(hr) > 1.7)
A = np.c_[np.ones(far.sum()), y[far] - y[far].mean(), sy[far] - sy[far].mean(), hr[far]]
co = np.linalg.lstsq(A, r[far], rcond=None)[0]; print("ppm per pixel out of transit: y %.0f, width %.0f" % (co[1], co[2]))
for v in ("sci", "pub"):
    d = read(v); n = len(d["data"]); lo = np.loadtxt(TOP / DET / f"bins_{v}.txt")
    amp = []
    for c in range(n):
        fc, ec = d["data"][c], d["err"][c]; g = kept & (d["mask"][c] == 0) & np.isfinite(fc) & (ec > 0)
        rc, _ = residual(t, fc, ec, d["exotic-ld_quad"][c], g & np.logical_not(win))
        sd = rc[g].std(); j = g & win; amp.append((rc[j].mean(), sd / np.sqrt(j.sum())))
    amp = np.array(amp); w = 1 / amp[:, 1]**2; mean = (amp[:, 0] * w).sum() / w.sum()
    print(v, f"dip by channel (ppm, window left out of the fit): mean {mean:+.0f} +- {w.sum()**-.5:.0f}, chi2 about it {(w * (amp[:,0]-mean)**2).sum():.0f} for {n-1}")
    if v == "sci": print("   ", " ".join(f"{l.mean():.2f}:{x[0]:+.0f}({x[1]:.0f})" for l, x in zip(lo, amp)))
full = lsf.fit_channels(s, TOP, "pub", orbit)
real = lsf.removed_ranges
lsf.removed_ranges = lambda *q: (real(*q)[0], real(*q)[1] & np.logical_not(win))
cut = lsf.fit_channels(s, TOP, "pub", orbit)
for name, q in (("all integrations", full), ("dip left out", cut)):
    g = group_bar(q, DET, str(PAPER / s["pub_file"]), s["fit_band_um"])
    print(f"{name}: error ratio ours/published {g['median_error_ratio_ours_over_published']:.3f}, offset {g['offset_ppm']:+.1f}, scatter mult {g['median_scatter_mult']:.3f}, slope/err {g['slope_over_scaled_err']:.2f}")
dd = (cut.rp**2 - full.rp**2) * 1e6; se = 2 * full.rp * full.err_lo * 1e6
print(f"dip left out: depth change mean {dd.mean():+.1f} ppm, largest shape change {np.abs((dd - dd.mean()) / se).max():.2f} of a bin error; errors x {np.median(cut.err_lo / full.err_lo):.3f}, scatter x {np.median(cut.scatter_mult / full.scatter_mult):.4f}")

# Orbit: mid-transit, a/R* and inclination free in the white light curve, with and without the dip
from scipy.optimize import least_squares  # noqa: E402
d = read("sci"); u = d["exotic-ld_quad_white"][0]; q = batman.TransitParams()
q.per, q.ecc, q.w, q.limb_dark, q.u = s["period"], 0.0, 90.0, "quadratic", list(u)
q.t0, q.a, q.inc, q.rp = 0.0, o["a_value"], o["inc_value"], 0.1205
for name, use in (("all integrations", good), ("dip left out", good & np.logical_not(win))):
    x, y_, e_ = t[use] - t0, f[use], e[use]; M = batman.TransitModel(q, x)
    def res(v):
        q.t0, q.a, q.inc, q.rp = v[0] / 86400, o["a_value"] + v[1], o["inc_value"] + v[2], v[3]
        return (M.light_curve(q) * (v[4] + v[5] * (x - x.mean())) - y_) / e_
    def jac(v):
        h = np.array([1.0, 0.002, 0.002, 1e-5, 1e-5, 1e-4])
        return np.stack([(res(v + h * k) - res(v - h * k)) / (2 * h @ k) for k in np.eye(6)], 1)
    z = least_squares(res, [0, 0, 0, 0.1205, np.median(y_), 0], x_scale=[1, 0.02, 0.03, 1e-4, 1e-4, 1e-3], xtol=1e-12, ftol=1e-12, gtol=1e-12, jac=jac)
    c = np.sqrt(np.diag(np.linalg.inv(z.jac.T @ z.jac)) * 2 * z.cost / (x.size - 6))
    print(f"orbit free, {name}: t0 {z.x[0]:+.2f} +- {c[0]:.2f} s from the planet's, a/R* {o['a_value'] + z.x[1]:.3f} +- {c[1]:.3f}, inc {o['inc_value'] + z.x[2]:.3f} +- {c[2]:.3f}, depth {z.x[3]**2*1e6:.0f}")
