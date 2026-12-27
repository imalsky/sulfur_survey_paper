"""Do the published channels line up with ours? Shared photon noise makes neighbouring-bin wiggles agree only at the right wavelength."""
import sys, numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src"); from digit import spectra
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"; z = np.load(W + "N/final.npz"); k = "their window 147-1665, glitch out"
w = z["wave"]; a = z[k][0] * 1e6; p = z["d_pub"] * 1e6; ea = z[k][1] * 1e6; ep = z["e_pub"] * 1e6; n = len(w)
def hp(x): return x - np.polyval(np.polyfit(w, x, 3), w)
print("bins", n, "median error ours, published", np.median(ea), np.median(ep)); A, P = hp(a), hp(p)
for lag in range(-4, 5):
    i = np.arange(max(0, lag), min(n, n + lag)); j = i - lag; f = lambda s: np.corrcoef(A[i[s]], P[j[s]])[0, 1]
    m = len(i); print(f"lag {lag:+d} corr all {f(slice(None)):+.2f}  blue half {f(slice(0, m // 2)):+.2f} red half {f(slice(m // 2, None)):+.2f}")
print("reversed", np.corrcoef(A, P[::-1])[0, 1])
print("wave   ours  published  diff  error"); [print(f"{w[q]:.3f} {a[q]:7.0f} {p[q]:7.0f} {a[q]-p[q]:+6.0f}  {ep[q]:4.0f}") for q in range(n)]
s = spectra(); m, o, t = (s[x, "nrs2"] for x in ("main", "opt", "tib")); c = (m["lo"] + m["hi"]) / 2
print("wide bins, noise shared between the paper's reductions: corr main-opt %.2f main-tib %.2f opt-tib %.2f" % tuple(np.corrcoef(x["d"] - np.polyval(np.polyfit(c, x["d"], 3), c), y["d"] - np.polyval(np.polyfit(c, y["d"], 3), c))[0, 1] for x, y in ((m, o), (m, t), (o, t))))
lo, hi = z["lo"], z["hi"]; r = np.array([np.average(a[(w > l) & (w < h)]) if ((w > l) & (w < h)).any() else np.nan for l, h in zip(m["lo"], m["hi"])]); g = np.isfinite(r)
for nm, x in (("main", m), ("opt", o), ("tib", t)):
    y = x["d"] * 1e6; print("ours on wide bins with", nm, "corr %.2f" % np.corrcoef(r[g] - np.polyval(np.polyfit(c[g], r[g], 3), c[g]), y[g] - np.polyval(np.polyfit(c[g], y[g], 3), c[g]))[0, 1], "rms %.0f" % (r[g] - y[g]).std())
