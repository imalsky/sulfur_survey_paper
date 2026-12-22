"""Task 1: our production spectrum against variants of the published reference, with compare.py's bar statistics:
Table 3 (the pass-bar reference), the spectrum implied by Fig. 7 (deconvolved; null-space ambiguity noted), and
Table 3 or ours smoothed with 3- and 7-point boxcars (same filter on both sides and on one side)."""
import sys
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F
_, dp, ep = F.reference()
pr = F.production(); d, e, wm = pr["d"].to_numpy(), pr["e"].to_numpy(), pr["wave"].to_numpy()
fig = np.loadtxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/fig7_unsmoothed.csv", delimiter=",", skiprows=1)
assert np.allclose(fig[:, 1], dp, atol=0.5), "fig7 table column is not the reference"
def show(tag, dd, ref, ee=e, er=ep, w=wm):
    b = F.bar_slope(w, dd, ee, ref, er)
    print(f"{tag:52s} slope {b['slope']:+6.1f} +- {b['slope_err_scaled']:4.1f} ({b['n_sigma']:.2f}); offset {b['offset']:+6.1f}")
show("ours vs Table 3 (production bar)", d, dp)
show("ours vs Fig.7-implied (sparse deconvolution)", d, fig[:, 2])
print("slope of (Fig.7-implied - Table 3), bar weights:", round(F.fixed_slope(wm, fig[:, 2] - dp, np.hypot(e, ep)), 2), "ppm/um")
for n in (3, 7):
    k = np.ones(n) / n
    v = slice(n // 2, 100 - n // 2)
    sp = np.convolve(dp, k, "valid"); so = np.convolve(d, k, "valid")
    show(f"box{n}(ours) vs box{n}(Table 3), valid bins", so, sp, e[v], ep[v], wm[v])
    show(f"ours vs box{n}(Table 3), valid bins", d[v], sp, e[v], ep[v], wm[v])
    for mode in ("same", "nearest", "reflect"):
        if mode == "same":
            s2 = np.convolve(dp, k, "same")
        else:
            from scipy.ndimage import uniform_filter1d
            s2 = uniform_filter1d(dp, n, mode=mode)
        show(f"ours vs box{n}(Table 3) all 100, edges '{mode}'", d, s2)
dp2 = dp.copy(); dp2[20] -= 50; dp2[23] -= 100
show("ours vs Table 3 with bins 20,23 as Fig. 7", d, dp2)
dp3 = dp.copy(); dp3[70:90] -= 20
show("ours vs Table 3 with bins 70-89 -20 as Fig. 7", d, dp3)
