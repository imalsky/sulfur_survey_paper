"""Slope of each full reduction of the paper's integrations (segments 4 and 5) against the published NRS2 spectrum -> full_arms.csv"""
import csv
from pathlib import Path

import numpy as np

W = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace")
ARMS = {
    "N": "all stated settings; mask 0073 and superbias 0429; two Eureka! repairs off (the closest replica)",
    "C5": "N with the two Eureka! repairs on",
    "T5": "C5 with the current mask 0080 and superbias 0474",
    "Q1": "N made with Eureka! 1.0, jwst 1.12.2, CRDS 1303",
    "N2": "N with background from 4 rows, aperture 2 rows",
    "N3": "N with no smoothing of the extraction profile",
    "N5": "N with extraction thresholds 3, 5 and 10",
    "FM": "N with a mean Stage 3 background",
    "FD": "N with the template defaults of Eureka! 1.1 where the paper states nothing",
    "XL": "N without the linearity correction",
} | {f"D{k}": f"N on raw counts changed at random by 1, seed {k}" for k in range(1, 7)}
rows = []
for arm, what in ARMS.items():
    z = np.load(W / arm / "final.npz")
    row = [arm, what]
    for window in ("their window 147-1665, glitch out", "their window, glitch kept"):
        depth, error = z[window]
        diff, scale = (depth - z["d_pub"]) * 1e6, np.hypot(error, z["e_pub"]) * 1e6
        fit, cov = np.polyfit(z["wave"], diff, 1, w=1 / scale, cov=True)
        about = (diff - np.polyval(fit, z["wave"])).std()
        row += [f"{fit[0]:.1f}", f"{cov[0, 0] ** 0.5:.1f}", f"{abs(fit[0]) / cov[0, 0] ** 0.5:.2f}", f"{about:.0f}"]
    rows.append(row)
    print(*row, sep=" | ")
head = ["slope (ppm/um)", "scaled error (ppm/um)", "slope in scaled errors", "rms about the line (ppm)"]
with (Path(__file__).parent / "full_arms.csv").open("w", newline="") as f:
    csv.writer(f).writerows([["arm", "what", *(f"{h}, glitch out" for h in head), *(f"{h}, glitch kept" for h in head)], *rows])
