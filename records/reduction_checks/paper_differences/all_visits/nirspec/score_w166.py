"""Score the combined WASP-166b run (and the LS rungs) with compare.group_bar; also the all-files-frame correction."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
from score import score, line
import lib as L
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec/"
SUF = sys.argv[1] if len(sys.argv) > 1 else ""
df = pd.read_csv(OUT + f"w166_combined_emcee{SUF}.csv")
lo, hi = df.wave_low.to_numpy(), df.wave_hig.to_numpy()
rp_med = df.med_rp.to_numpy(); rp_lsq = df.lsq_rp.to_numpy()
e_post = rp_med * (df.elo + df.ehi).to_numpy()    # depth error = 2 rp * 0.5(lo+hi)
print("baseline (current compare, our orbit, fixed MPS LD):")
v = L.our_visit("WASP-166b", "nrs1")
print("  ", line(score("WASP-166b", "nrs1", v["lo"], v["hi"], v["d_emcee"], v["e_ours"])))
print("A: Mayo orbit + free LD + line+trace terms, LEAST SQUARES (rung 6, unbinned):")
d_l = rp_lsq**2
print("  ", line(score("WASP-166b", "nrs1", lo, hi, d_l, e_post)))
print("B: same, POSTERIOR MEDIAN (emcee, time-binned x8), errors = posterior 16-84:")
g = score("WASP-166b", "nrs1", lo, hi, rp_med**2, e_post); print("  ", line(g))
w = 1 / (np.hypot(e_post, 1.0 * 0 + e_post) ** 2)
# posterior median minus LS
print("  median-LS depth, mean ppm: %.1f  scatter %.1f" % ((rp_med**2 - d_l).mean() * 1e6, (rp_med**2 - d_l).std() * 1e6))
# C: add all-six-files median frame correction (arms drv_nf6 - drv_nf1, free-LD column, published orbit LS)
A = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_w166/arms/"
n1, n6 = pd.read_csv(A + "drv_nf1.csv"), pd.read_csv(A + "drv_nf6.csv")
print("drv_nf1 vs nf6 rows:", len(n1), len(n6), "columns", list(n1.columns))
ok = (np.abs(n1.wave_low.to_numpy()[:, None] - lo[None, :]) < 1e-5).any(axis=1)
corr = {}
for a, b, f1, f6 in zip(n1.wave_low, n1.wave_hig, n1.free_ppm, n6.free_ppm):
    m = np.flatnonzero((np.abs(lo - a) < 1e-5) & (np.abs(hi - b) < 1e-5))
    if len(m) == 1:
        corr[m[0]] = (f6 - f1) * 1e-6
idx = np.array(sorted(corr)); c = np.array([corr[i] for i in idx])
print("  frame correction (nf6-nf1, free LD), ppm: n=%d mean %.1f; by third:" % (len(idx), c.mean() * 1e6),
      [round(x.mean() * 1e6, 1) for x in np.array_split(c, 3)])
dd = rp_med**2 + np.array([corr.get(i, 0.0) for i in range(len(lo))])
print("C: B + all-six-files median frame (depth shift from drv_nf6 - drv_nf1 tables; NOT a Stage 4 rerun):")
g = score("WASP-166b", "nrs1", lo, hi, dd, e_post); print("  ", line(g))
print("   unmatched bins in the correction:", len(lo) - len(idx))
