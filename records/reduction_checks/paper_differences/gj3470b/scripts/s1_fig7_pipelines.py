"""Slopes between Beatty et al.'s three reductions as plotted in Fig. 7 (7-point boxcars, valid bins), and of our
production spectrum (same boxcar) against each. Errors: the bar's quadrature error per bin, smoothed as the data
(boxcar of variances / 7), scaled by the scatter about the line (the 7-point smoothing correlates neighbours, so
these errors are approximate)."""
import sys
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F
a = np.loadtxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/fig7_f322w2_curves.csv", delimiter=",", skiprows=1)
w, peg, t3s, eur, tsh = a.T
pr = F.production(); d = pr["d"].to_numpy(); e = pr["e"].to_numpy()
_, dp, ep = F.reference()
k = np.ones(7) / 7
ours = np.convolve(d, k, "valid")
sig = np.sqrt(np.convolve(e**2 + ep**2, k, "valid") / 7)
x = w - w.mean()
def sl(tag, v):
    co, cov = np.polyfit(x, v, 1, w=1 / sig, cov="unscaled")
    chi = np.sum(((v - np.polyval(co, x)) / sig) ** 2) / (len(x) - 2)
    print(f"{tag:34s} slope {co[0]:+6.1f} +- {np.sqrt(cov[0, 0] * max(chi, 1)):4.1f} ppm/um (naive, neighbours correlated); mean {v.mean():+6.1f}")
sl("Fig7 Eureka! - Fig7 Pegasus", eur - peg)
sl("Fig7 tshirt - Fig7 Pegasus", tsh - peg)
sl("Fig7 Pegasus - box7(Table 3)", peg - t3s)
sl("box7(ours) - box7(Table 3)", ours - t3s)
sl("box7(ours) - Fig7 Pegasus", ours - peg)
sl("box7(ours) - Fig7 Eureka!", ours - eur)
sl("box7(ours) - Fig7 tshirt", ours - tsh)
