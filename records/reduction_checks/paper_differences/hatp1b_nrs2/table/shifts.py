"""HAT-P-1b NRS2, Ashtari et al. 2026 journal table (dbf2.txt): scatter of column X minus column Y with Y shifted by
k bins, blue and red of a split, for X, Y in {ours (production lsq), Eureka!, FIREFLy, Tswift}. A column that is
shifted shows a lower scatter at k != 0 on one side.  usage: shifts.py  (writes shifts.log)"""
import numpy as np, pandas as pd
L = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/nirspec_slopes_round2/logs"
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/aj172_275_HAT-P-1b/dbf2.txt"
rows = [[float(x) for x in l.split()] for l in open(P) if len(l.split()) == 9 and l.split()[0][0].isdigit() and "." in l.split()[0]]
a = np.array(rows); a = a[a[:, 0] > 3.77]
w = a[:, 0]
cols = {"Eureka": a[:, 2], "FIREFLy": a[:, 5], "Tswift": a[:, 7], "ours": pd.read_csv(f"{L}/hp1_depths_prod_base.csv").depth.to_numpy()}
assert np.allclose(pd.read_csv(f"{L}/hp1_depths_prod_base.csv").wave, w, atol=1e-3)
out = open("shifts.log", "w")
def say(s): print(s); print(s, file=out)
for split in (4.44, 4.64):
    say(f"== split at {split} um ==")
    for x in cols:
        for y in cols:
            if x >= y: continue
            line = f"{x:8s} - {y:8s}:"
            for side, sel in (("blue", w < split), ("red", w >= split)):
                idx = np.flatnonzero(sel)
                parts = []
                for k in (-1, 0, 1):
                    j = idx + k; ok = (j >= 0) & (j < len(w)) & np.isin(j, idx)
                    d = cols[x][idx[ok]] - cols[y][j[ok]]
                    parts.append(f"k{k:+d} {np.std(d - d.mean()):5.1f}")
                line += f"  {side}: " + " ".join(parts)
            say(line)
