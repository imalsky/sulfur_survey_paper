"""Slope of the CPM spectrum against a fixed regularisation strength (same alpha for every channel), full data,
stdspec, cut 10, with the regularised and the unregularised depth correction.

usage: python alpha_scan.py NPROC  -> prints a table; ../logs/alpha_scan.csv
"""
import sys
from multiprocessing import Pool

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work")
import numpy as np
import pandas as pd

import run_tests as R

LOG10A = np.arange(-8.0, 6.01, 1.0)
x = R.lcs.pinned_bins().mean(axis=1)[:25]
dprod, eprod = R.E.production_pub()
dcas, ecas = R.E.cascade_pub()
sig = np.hypot(eprod, ecas[:25])
ctrl = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work/out_v2/depths_R_opt_c6.npy")[0] \
    if len(sys.argv) > 2 else None


def one(args):
    la, rdc, cut = args
    spec = ("cpm", "stdspec", cut, dict(lam=(1e-3, 1e6, 180), regularize_dc=rdc))
    d, (al, dca) = R.fit_variant("scan", spec, np.arange(R.NT), alpha=np.full(35, 10.0**la))
    s, se = R.E.weighted_slope(x, d - dcas[:25], sig)
    return dict(log10_alpha=la, regularize_dc=rdc, cut=cut, slope_vs_cascade=s, scaled_err=se,
                mean_minus_cascade_ppm=float(np.mean(d - dcas[:25]) * 1e6), dc_alpha=dca,
                min_depth_ppm=float(d.min() * 1e6), max_depth_ppm=float(d.max() * 1e6))


if __name__ == "__main__":
    jobs = [(la, rdc, cut) for la in LOG10A for rdc in (True, False) for cut in (10, 75)]
    with Pool(int(sys.argv[1])) as p:
        rows = p.map(one, jobs)
    t = pd.DataFrame(rows).sort_values(["cut", "regularize_dc", "log10_alpha"])
    t.to_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/logs/alpha_scan.csv", index=False,
             float_format="%.3g")
    pd.set_option("display.width", 200)
    print(t.round(1).to_string(index=False))
