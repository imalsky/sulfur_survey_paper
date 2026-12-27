"""Fit the light curves Eureka! 1.1 made (Stages 3 and 4) exactly as the replica's, and compare. v11score.py"""
import sys; W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"; N = W + "N"
sys.path.insert(0, N + "/code/reduction_pipeline")
import compare, least_squares_fit, reduce
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec"); sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
import lib as L, numpy as np, glob, h5py
from score import score, line
v = L.our_visit("LTT9779b", "nrs2"); h = h5py.File(glob.glob(W + "V11/data/inhouse_reductions/LTT9779b/nrs2/Stage4*/**/*LCData.h5", recursive=True)[-1], "r")
t = h["time"][()]; F = h["data"][()].astype(float); E = h["err"][()].astype(float); m = h["mask"][()].astype(bool) | np.logical_not(np.isfinite(F)); print("shapes", F.shape, v["flux"].shape, "time offset s", np.median(t - v["time"]) * 86400, "bins equal", np.allclose(h["wave_low"][()], v["lo"]))
r = F / np.nanmedian(F, 1)[:, None] / (v["flux"] / np.nanmedian(v["flux"], 1)[:, None]) - 1; g = np.logical_not(m | v["mask"]); print("1.1 against 1.4 light curves: scatter ppm by bin, median", round(np.median([np.nanstd(r[k][g[k]]) for k in range(len(r))]) * 1e6), "masked points 1.1, 1.4", m.sum(), v["mask"].sum())
i = np.arange(len(t)); n = np.load(N + "/final.npz")
for name, gl in (("their window 147-1665, glitch out", True), ("their window, glitch kept", False)):
    mm = m | ((i < 147) | (i > 1665) | (gl & ((i == 856) | (i == 857))))[None]
    d, e, *_ = L.fit_all(t, np.where(m, 1, F), np.where(m, 1, E), mm, v["orbit"], v["ld"]); y = (d - v["d_pub"]) * 1e6; print("1.1", name, line(score("LTT9779b", "nrs2", v["lo"], v["hi"], d, e)), "rms about line %.0f" % (y - np.polyval(np.polyfit(v["wave"], y, 1), v["wave"])).std())
    dd = (d - n[name][0]) * 1e6; p, C = np.polyfit(v["wave"], dd, 1, cov=True); print("   1.1 minus replica: mean %+.1f slope %+.1f +- %.1f rms %.1f" % (dd.mean(), p[0], C[0, 0]**.5, dd.std()))
