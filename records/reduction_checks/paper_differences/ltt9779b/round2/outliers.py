"""The two odd channels in every version of our reduction, the tilt without them, and robust shares of the glitch and the linearity correction."""
import glob, os, numpy as np
from scipy.optimize import minimize
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"; k = "their window 147-1665, glitch out"; kk = "their window, glitch kept"
z = np.load(W + "N/final.npz"); w, p, pe = z["wave"], z["d_pub"], z["e_pub"]; b = [int(np.argmin(abs(w - x))) for x in (4.772, 5.041)]; keep = np.ones(len(w), bool); keep[b] = False
def slope(y, s, m): q, C = np.polyfit(w[m], y[m], 1, w=1 / s[m], cov=True); return q[0], C[0, 0]**.5
R = {}
for a in ("T5", "C5", "N", "N2", "N3", "N5", "Q1", "XL"):
    if not os.path.exists(W + a + "/final.npz"): print(a, "no final.npz"); continue
    q = np.load(W + a + "/final.npz")
    for lab, key in (("glitch out", k), ("glitch kept", kk)):
        if key not in q.files: continue
        d, e = q[key]; R[a, lab] = d; y = (d - p) * 1e6; s = np.hypot(e, pe) * 1e6; print(f"{a:3s} {lab:11s} at 4.772 {y[b[0]]:+5.0f} at 5.041 {y[b[1]]:+5.0f} | slope all %+.1f +- %.1f, without the two %+.1f +- %.1f, mean without %+.1f, rms %.0f" % (*slope(y, s, keep | True), *slope(y, s, keep), y[keep].mean(), (y[keep] - np.polyval(np.polyfit(w[keep], y[keep], 1), w[keep])).std()))
h = np.load(W + "byhand.npz")
for n in h.files: y = (h[n][0] - p) * 1e6; print(f"by hand {n:32s} at 4.772 {y[b[0]]:+5.0f} at 5.041 {y[b[1]]:+5.0f}")
d = R["N", "glitch out"]; G = R["N", "glitch kept"] - d; X = R["XL", "glitch out"] - d; print("glitch effect ppm by bin", (G * 1e6).round().astype(int))
def fit(cols, name):
    A = np.array(cols).T * 1e6; y = (p - d) * 1e6; nu = 4
    def nll(t): s = np.exp(t[-1]); return ((nu + 1) / 2 * np.log1p(((y - A @ t[:-1]) / s)**2 / nu) + np.log(s)).sum()
    r = minimize(nll, np.r_[np.zeros(A.shape[1]), np.log(45)], method="BFGS"); print(f"{name:45s}", " ".join(f"{a:+.2f}+-{c:.2f}" for a, c in zip(r.x[:-1], np.diag(r.hess_inv)[:-1]**.5)), f"scale {np.exp(r.x[-1]):.0f} nll {r.fun:.2f}")
o = np.full(len(w), 1e-5); t = (w - w.mean()) * 1e-5
fit([o * 0], "nothing"); fit([o], "offset (10 ppm)"); fit([o, t], "offset, slope (10 ppm/um)"); fit([G], "glitch"); fit([G, o], "glitch, offset"); fit([X], "linearity"); fit([X, o], "linearity, offset"); fit([G, X], "glitch, linearity"); fit([G, X, o], "glitch, linearity, offset"); fit([G, X, o, t], "glitch, linearity, offset, slope")
