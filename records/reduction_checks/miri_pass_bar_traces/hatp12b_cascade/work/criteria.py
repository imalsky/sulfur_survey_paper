"""CPM with each of CASCADe's regularisation criteria (gcv, rgcv, press, aicc, mse), template grid, full data.

usage: python criteria.py NPROC -> ../logs/criteria.csv
"""
import sys
from multiprocessing import Pool

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work")
import numpy as np
import pandas as pd

import run_tests as R

x = R.lcs.pinned_bins().mean(axis=1)[:25]
dprod, eprod = R.E.production_pub()
dcas, ecas = R.E.cascade_pub()
sig = np.hypot(eprod, ecas[:25])


def one(args):
    crit, cut = args
    spec = ("cpm", "stdspec", cut, dict(lam=(1e-3, 1e6, 180), regularize_dc=True, criterium=crit))
    d, (al, dca) = R.fit_variant("crit", spec, np.arange(R.NT))
    s, se = R.E.weighted_slope(x, d - dcas[:25], sig)
    return dict(criterium=crit, cut=cut, slope_vs_cascade=s, scaled_err=se,
                mean_minus_cascade_ppm=float(np.mean(d - dcas[:25]) * 1e6),
                median_log10_alpha_compared=float(np.median(np.log10(al[:25]))),
                n_alpha_at_grid_edge=int(np.sum((al <= 1e-3 * 1.0001) | (al >= 1e6 * 0.9999))), dc_alpha=dca)


if __name__ == "__main__":
    jobs = [(c, cut) for c in ("gcv", "rgcv", "press", "aicc", "mse") for cut in (10, 75)]
    with Pool(int(sys.argv[1])) as p:
        rows = p.map(one, jobs)
    t = pd.DataFrame(rows)
    t.to_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/logs/criteria.csv", index=False,
             float_format="%.3g")
    pd.set_option("display.width", 200)
    print(t.round(2).to_string(index=False))
