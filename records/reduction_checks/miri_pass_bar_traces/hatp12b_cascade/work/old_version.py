"""CPM in the CASCADe 1.2.11-and-earlier regularisation mode (time, position, FWHM unpenalised) and time order 1,
template defaults, full data only (no bootstrap). Writes logs/old_version.csv.
usage: python old_version.py NPROC"""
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
ctrl = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work/out_v2/depths_R_opt_c6.npy")[0]
nob = np.arange(25) >= 2


def sl(d, k):
    return np.polyfit(x[k] - x[k].mean(), d[k], 1, w=1 / sig[k])[0] * 1e6


def one(a):
    cut, torder, unreg = a
    spec = ("cpm", "stdspec", cut, dict(lam=(1e-3, 1e6, 180), regularize_dc=True, unreg_additional=unreg, torder=torder))
    d, (al, dca) = R.fit_variant("old", spec, np.arange(R.NT))
    allk = np.ones(25, bool)
    return dict(cut=cut, time_order=torder, additional_unpenalised=unreg, slope_vs_cascade=sl(d - dcas[:25], allk),
                slope_vs_cascade_wo2=sl(d - dcas[:25], nob), shift_vs_control=sl(d - ctrl, allk),
                shift_vs_control_wo2=sl(d - ctrl, nob), mean_minus_cascade_ppm=float(np.mean(d - dcas[:25]) * 1e6),
                median_log10_alpha=float(np.median(np.log10(al[:25]))), dc_alpha=dca)


if __name__ == "__main__":
    jobs = [(c, o, True) for c in (10, 75, 195) for o in (1, 2)] + [(c, 1, False) for c in (40, 75, 120, 195)]
    with Pool(int(sys.argv[1])) as p:
        t = pd.DataFrame(p.map(one, jobs))
    t.to_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/logs/old_version.csv", index=False,
             float_format="%.3g")
    pd.set_option("display.width", 220)
    print(t.round(1).to_string(index=False))
    allk = np.ones(25, bool)
    print("R_opt_c6 control slope vs CASCADe wo2", round(sl(ctrl - dcas[:25], nob), 1),
          "production wo2", round(sl(dprod - dcas[:25], nob), 1))
