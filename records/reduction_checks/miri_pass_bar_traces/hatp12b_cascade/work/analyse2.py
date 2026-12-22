"""Variant table and paired shifts from the bootstrap depth files.

usage: python analyse2.py  -> ../logs/variants.csv, ../logs/pairs.csv
Slopes are compare.group_bar's weighted line (w = 1/hypot(production error, CASCADe error)) over the 25 compared
bins; shift errors are the standard deviation over the common bootstrap samples of the paired slope difference.
"""
import glob
import os
import sys

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work")
import numpy as np
import pandas as pd

import engine as E
import lcs

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade"
wave = lcs.pinned_bins().mean(axis=1)[:25]
dprod, eprod = E.production_pub()
dcas, ecas = E.cascade_pub()
dcas, ecas = dcas[:25], ecas[:25]
sig = np.hypot(eprod, ecas)


def slope(d, keep=None):
    k = np.ones(25, bool) if keep is None else keep
    x = wave[k] - wave[k].mean()
    return np.polyfit(x, d[k], 1, w=1 / sig[k])[0] * 1e6


D = {}
for sub in ("out", "out_v2", "out_v2c"):
    for f in glob.glob(f"{W}/work/{sub}/depths_*.npy"):
        n = os.path.basename(f)[7:-4]
        if sub == "out" and not n.startswith("P_"):
            continue  # the first CPM run had the CASCADe normalisation missing; R_ are in out_v2
        D[n] = np.load(f)
rows = []
for n, d in sorted(D.items()):
    s, se = E.weighted_slope(wave, d[0] - dcas, sig)
    off = np.sum((d[0] - dcas) / sig**2) / np.sum(1 / sig**2)
    rows.append(dict(variant=n, slope_vs_cascade=s, scaled_err=se, own_slope=slope(d[0]),
                     own_slope_boot_err=np.std([slope(b) for b in d[1:]], ddof=1),
                     offset_vs_cascade_ppm=off * 1e6,
                     median_abs_resid=float(np.median(np.abs((d[0] - dcas - off) / sig))), nboot=len(d) - 1))
rows.append(dict(variant="production_emcee", slope_vs_cascade=E.weighted_slope(wave, dprod - dcas, sig)[0],
                 scaled_err=E.weighted_slope(wave, dprod - dcas, sig)[1], own_slope=slope(dprod),
                 offset_vs_cascade_ppm=np.sum((dprod - dcas) / sig**2) / np.sum(1 / sig**2) * 1e6))
t = pd.DataFrame(rows)
t.to_csv(f"{W}/logs/variants.csv", index=False, float_format="%.2f")
pd.set_option("display.width", 250)
print(t.round(1).to_string(index=False))
print("CASCADe own slope (these weights)", round(slope(dcas), 1))

pairs = [("R_std_c6", "R_opt_c6"), ("R_std_c30", "R_opt_c30"), ("R_opt_c30", "R_opt_c6"), ("R_std_c30", "R_std_c6"),
         ("P_std_c6", "P_opt_c6"), ("P_std_c75", "P_opt_c75"), ("P_std_c195", "P_opt_c195"),
         ("P_std_c75", "R_std_c6"), ("P_opt_c75", "R_opt_c6"),
         ("C_opt_c10", "C_std_c10"), ("C_opt_c75", "C_std_c75")]
pairs += [(f"C_std_c{c}", "R_std_c6") for c in (5, 10, 40, 75, 120, 195)]
pairs += [(f"C_std_c{c}", "R_opt_c6") for c in (5, 10, 40, 75, 120, 195)]
pairs += [("C_opt_c75", "R_opt_c6"), ("C_opt_c10", "R_opt_c6")]
pairs += [(v, "C_std_c10") for v in ("Cex_std_c10", "Cnodc_std_c10", "Ct1_std_c10", "Cnofwhm_std_c10", "Cdp3_std_c10")]
nob = np.arange(25) >= 2
prow = []
for a, b in pairs:
    if a not in D or b not in D:
        continue
    A, B = D[a], D[b]
    nb = min(len(A), len(B)) - 1
    sb = [slope(A[i] - B[i]) for i in range(1, nb + 1)]
    sb2 = [slope(A[i] - B[i], nob) for i in range(1, nb + 1)]
    mb = [np.mean(A[i] - B[i]) * 1e6 for i in range(1, nb + 1)]
    prow.append(dict(variant=a, minus=b, slope_shift=slope(A[0] - B[0]), boot_err=np.std(sb, ddof=1),
                     slope_shift_without_2_bluest=slope(A[0] - B[0], nob), boot_err_wo2=np.std(sb2, ddof=1),
                     mean_shift_ppm=np.mean(A[0] - B[0]) * 1e6, mean_boot_err=np.std(mb, ddof=1), nboot=nb))
p = pd.DataFrame(prow)
p.to_csv(f"{W}/logs/pairs.csv", index=False, float_format="%.2f")
print(p.round(1).to_string(index=False))
