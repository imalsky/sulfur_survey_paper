"""One start-of-visit rule for NIRCam: every bin's depth with a line only and with a line plus one exponential ramp, on the light curves in use (30 min cut).

    ramp.py NAME nrcalong OUT_DIR      (Eureka! Python; the orbit and limb darkening are the production fit's)

The ramp's rate comes from the white light (best of a grid), its size is free in every bin. BIC is line less ramp: positive prefers the ramp.
"""
import pathlib, sys
import numpy as np
T = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/fake_transits_nirspec_nircam_soss/tilt")
src = (T / "tilt.py").read_text(); exec(compile(src[: src.index("def lsq(")], "tilt", "exec"))
t0 = t[keep][0]; RATES = np.geomspace(5, 100, 50)  # per day, the range of the MIRI rule
def fit(A, y, g):
    N = np.linalg.inv(A[g].T @ A[g]); b = N @ (A[g].T @ y[g]); r = y[g] - A[g] @ b; return b, r, np.sqrt(np.diag(N) * r.var(ddof=A.shape[1])), g.sum()
w = np.array([1 / s**2 for *_, s in data]); G = np.stack([g for g, *_ in data]); Y = np.stack([y for _, y, _ in data]); ww = w[:, None] * G; gw = ww.sum(0) > 0
W = (ww * np.nan_to_num(Y)).sum(0) / np.where(gw, ww.sum(0), 1); D = sum(a * dip(k, 0) for k, a in enumerate(w)) / w.sum(); one = np.ones(n); gw &= keep & (G.mean(0) > .9)
def chi(A): _, r, e, m = fit(A, W, gw); return (r**2).sum(), m
c0, m = chi(np.stack([D, one, x], 1)); cs = [chi(np.stack([D, one, x, np.exp(-q * (t - t0))], 1))[0] for q in RATES]; q = RATES[int(np.argmin(cs))]
bw = m * np.log(c0 / min(cs)) - 2 * np.log(m)
o = []
for k, (g, y, s) in enumerate(data):
    a = fit(np.stack([dip(k, 0), one, x], 1), y, g); b = fit(np.stack([dip(k, 0), one, x, np.exp(-q * (t - t0))], 1), y, g)
    o.append((-a[0][0] * 1e6, -b[0][0] * 1e6, a[2][0] * 1e6, b[2][0] * 1e6, a[3] * np.log((a[1] ** 2).sum() / (b[1] ** 2).sum()) - np.log(a[3]), b[0][3] * 1e6))
o = np.array(o); d = o[:, 1] - o[:, 0]; u = wl - wl.mean(); v = 1 / o[:, 2] ** 2; A = np.stack([one[:nb], u], 1); c = np.linalg.lstsq(A * np.sqrt(v)[:, None], d * np.sqrt(v), rcond=None)[0]
sl = 1 / np.sqrt((v * (u - (v * u).sum() / v.sum()) ** 2).sum())
print(f"RAMP {name:18s} rate {q:6.1f} /d ({24 * 60 / q:5.0f} min) white BIC gain {bw:7.1f} | bins that prefer it {np.sum(o[:, 4] > 0)} of {nb}, summed gain {o[:, 4].sum():+.0f} | ramp less line: mean {c[0]:+.1f} ppm, slope {c[1]:+.1f} ppm/um (quoted slope error {sl:.1f}), rms about it over the error {np.std((d - A @ c) / o[:, 2]):.2f} | error x{np.median(o[:, 3] / o[:, 2]):.2f} | in use: {'ramp' if ramp else 'line'}")
np.savetxt(f"{out}/ramp_{name}.csv", np.c_[wl, o], delimiter=",", header="wl_um,depth_line_ppm,depth_ramp_ppm,err_line,err_ramp,bic_gain,ramp_ppm", comments="", fmt="%.4f")
