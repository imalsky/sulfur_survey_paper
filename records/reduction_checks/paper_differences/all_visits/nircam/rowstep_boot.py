"""Row step's own change (new minus old light curves, one orbit = the current orbit), per NIRCam visit, as a function of wavelength, with a block bootstrap over time
(same blocks in all channels, so neighbouring channels stay correlated). Per channel: regress ln(f_new/f_old) on [d ln m/d rp, 1, t, (ramp)] over the integrations
kept in the new run and unmasked in both; depth change = 2 rp * coef (ppm). Writes out/rowstep_boot_<V>.json; the table is made by rowstep_table.py"""
import sys, json, numpy as np, pandas as pd, batman
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, ldfit as LF
V = sys.argv[1]; NB = 400; BL = 50
vis = LF.Visit(V); otop = L.old_topdir(V); lco = L.load(otop); lcn = vis.lc
assert lco["flux"].shape == lcn["flux"].shape and np.allclose(lco["t"], lcn["t"]), (lco["flux"].shape, lcn["flux"].shape)
a = vis.fit_all(); rp = np.array([r["rp"] for r in a]); w = lcn["edges"].mean(1); nch = vis.nch
err_ppm = np.array([2 * r["rp"] * r["err"] * 1e6 for r in a])
t_all = lcn["t"]; rng = np.random.default_rng(1)
nm = np.logical_not
designs, ys, idxs = [], [], []
for ch in range(nch):
    good = vis.kept & nm(lcn["mask"][ch]) & nm(lco["mask"][ch]) & np.isfinite(lcn["flux"][ch]) & np.isfinite(lco["flux"][ch]) & (lcn["flux"][ch] > 0) & (lco["flux"][ch] > 0)
    idxs.append(np.where(good)[0]); t = t_all[good]
    q = batman.TransitParams(); o = vis.orb; q.t0, q.per, q.a, q.inc, q.ecc, q.w = o["t0"], vis.per, o["a"], o["inc"], 0., 90.
    q.rp = rp[ch]; q.limb_dark, q.u = "quadratic", [float(x) for x in vis.u_ours[ch]]
    m = batman.TransitModel(q, t); q.rp = rp[ch]; m0 = m.light_curve(q); q.rp = rp[ch] + 1e-4; m1 = m.light_curve(q)
    cols = [(np.log(m1) - np.log(m0)) / 1e-4, np.ones_like(t), t - t.mean()]
    if vis.ramp: cols.append(np.exp(-vis.r1 * (t - t[0])))
    designs.append(np.column_stack(cols)); ys.append(np.log(lcn["flux"][ch][good] / lco["flux"][ch][good]))


def estimate(sel):
    d = np.empty(nch)
    for ch in range(nch):
        r = sel[ch]; X = designs[ch][r]; y = ys[ch][r]; c = np.linalg.lstsq(X, y, rcond=None)[0]; d[ch] = 2 * rp[ch] * c[0] * 1e6
    return d


full = estimate([np.arange(len(y)) for y in ys])


def wfit(d):
    wt = 1 / err_ppm ** 2; wm = np.sum(wt * w) / wt.sum(); x = w - wm; X = np.column_stack([np.ones_like(x), x]); A = X.T @ (X * wt[:, None]); b = np.linalg.solve(A, X.T @ (wt * d)); return b[0], b[1]


def quarters(d):
    qs = np.array_split(np.argsort(w), 4); return [np.average(d[i], weights=1 / err_ppm[i] ** 2) for i in qs]


m0_, s0_ = wfit(full); q0 = quarters(full)
nt = len(t_all); starts = np.arange(0, nt, BL); boots = []
for _ in range(NB):
    pick = rng.choice(len(starts), len(starts), replace=True); sel_blocks = np.concatenate([np.arange(starts[p], min(starts[p] + BL, nt)) for p in pick])
    cnt = np.bincount(sel_blocks, minlength=nt)
    sel = [np.repeat(np.arange(len(idxs[ch])), cnt[idxs[ch]]) for ch in range(nch)]
    d = estimate(sel); m_, s_ = wfit(d); boots.append([m_, s_] + quarters(d))
B = np.array(boots)
res = dict(visit=V, mean=m0_, mean_err=B[:, 0].std(), slope=s0_, slope_err=B[:, 1].std(), q=q0, q_err=list(B[:, 2:6].std(0)), wave_q=[float(w[i].mean()) for i in np.array_split(np.argsort(w), 4)], nb=NB, block=BL,
           boot_slope_mean=B[:, 1].mean(), delta=list(map(float, full)), wave=list(map(float, w)), err_ppm=list(map(float, err_ppm)))
json.dump(res, open(f"out/rowstep_boot_{V}.json", "w"))
print(V, "mean %.1f+-%.1f slope %.2f+-%.2f (boot mean %.2f) quarters" % (m0_, res["mean_err"], s0_, res["slope_err"], res["boot_slope_mean"]), np.round(q0, 1), np.round(res["q_err"], 1), flush=True)
