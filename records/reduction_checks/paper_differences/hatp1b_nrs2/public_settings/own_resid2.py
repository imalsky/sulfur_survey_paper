"""Binned own-model residuals of the figure NRS2 white curve and of ours (same model as wl_compare.py), and the
figure's own residual panel, around the ingress window. Prints a table; no file."""
import sys
import numpy as np
CAND = sys.argv[1]; sys.argv = ["x", "nrs2", "1", "40"]
exec(open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/r9/wl_compare.py").read().split("log = open")[0])
t, f = white(CAND)
j, ok = match(t)
keep = ok & np.isfinite(f[j])
T, A, B = tf[keep], ff[keep], f[j[keep]]
RS = fig["residual_sigma_interp"][keep]
dA, mA = fit(T, A); dB, mB = fit(T, B)
rA, rB = (A / mA - 1) * 1e6, (B / mB - 1) * 1e6
print("t_mid  fig_resid  our_resid  fig_panel_sigma  (ppm, 20-int bins)")
for b0 in range(440, 720, 20):
    s = slice(b0, b0 + 20)
    print(f"{T[s].mean()-60632:.4f} {b0:4d} {rA[s].mean():7.1f} {rB[s].mean():7.1f} {RS[s].mean():6.2f}")
