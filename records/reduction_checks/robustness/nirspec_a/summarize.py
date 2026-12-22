"""Collect the per-visit metrics into summary tables and apply the verdict criteria.

Criteria (per detector), each against the least-squares refit with production settings, in units of the median
production per-bin error:
  tilt = |slope| x (band width), curv = |quadratic term, band centre to edge|, band = |mean change 3.9-4.6 um minus the
  rest| (G395M and NRS2 only): each must be < 0.3.  Error bars: |median(error_alt / error_base) - 1| < 0.10.
A shape value >= 0.3 is labelled "coherent" when it exceeds 3 times its own error (scatter of the per-bin change about
the fitted term), else "scatter-like".
Verdict set = the alternatives of the task list (LD grids, free/prior LD, orbit literature/joint, quadratic and stated
baseline, start trims, clip, extraction); everything else is listed as an extra and kept out of the verdict.
"core" = the verdict set without the alternatives that add model freedom (free LD, prior LD, quadratic baseline).
"""
import glob

import numpy as np
import pandas as pd

HERE = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a"
SHAPE_LIM, ERR_LIM, DISFAVOUR = 0.3, 0.10, 4.0
ORDER = ["WASP-39b", "HAT-P-26b", "TOI-1130b", "WASP-96b", "HAT-P-12b", "WASP-166b"]
EXTRAS = {"ld_kurucz_nearest", "ld_mps1_nearest", "orb_catalogue", "orb_own_lsq_white", "orb_a_plus1sig",
          "orb_a_minus1sig", "base_flat", "base_linear_ramp", "trim_end_1800s", "s3_oldS3"}
FREEDOM = {"ld_prior0.1", "ld_free01", "base_quadratic"}

m = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{HERE}/results/metrics_*.csv"))], ignore_index=True)
for k in ("tilt", "curv", "band"):
    m[f"{k}_sig"] = m[f"{k}_ppm"] / m[f"{k}_err_ppm"]
m["tilt_ppm"] = m["tilt_over_err"] * m["med_err_ppm"]
absv = m[["tilt_over_err", "curv_over_err", "band_over_err"]].abs()
m["shape_max"] = absv.max(axis=1, skipna=True)
m["shape_driver"] = absv.fillna(-1).idxmax(axis=1).str.replace("_over_err", "")
sig = m[["tilt_sig", "curv_sig", "band_sig"]].abs()
m["driver_sig"] = [sig.loc[i, f"{d}_sig"] for i, d in zip(m.index, m["shape_driver"])]
m["shape_kind"] = np.where(m["driver_sig"] > 3, "coherent", "scatter-like")
m["err_change"] = m["err_ratio_median"] - 1.0
m["in_verdict"] = m["alternative"].isin(EXTRAS).eq(False)
m["adds_freedom"] = m["alternative"].isin(FREEDOM)
m["disfavoured_by_data"] = (m["dchi2_per_channel"] > DISFAVOUR) & m["group"].isin(["baseline", "orbit", "ld_grid", "ld_free"])
m["shape_fail"] = m["shape_max"] >= SHAPE_LIM
m["err_fail"] = m["err_change"].abs() >= ERR_LIM
m["planet"] = pd.Categorical(m["planet"], ORDER, ordered=True)
m = m.sort_values(["planet", "det"], kind="stable").reset_index(drop=True)
cols = ["planet", "det", "group", "alternative", "in_verdict", "adds_freedom", "offset_ppm", "slope_ppm_per_um",
        "slope_err", "tilt_ppm", "tilt_err_ppm", "tilt_over_err", "curv_ppm", "curv_err_ppm", "curv_over_err", "band_ppm",
        "band_err_ppm", "band_over_err", "shape_max", "shape_driver", "shape_kind", "err_change", "err_ratio_p16",
        "err_ratio_p84", "dchi2_per_channel", "dchi2_white", "disfavoured_by_data", "n_ld_bound", "shape_fail",
        "err_fail", "med_err_ppm", "note"]
m[cols].to_csv(f"{HERE}/results/all_alternatives.csv", index=False)


def tag(g):
    return ";".join(f"{a}[{d} {x:.2f} {k}]" for a, d, x, k in
                    zip(g["alternative"], g["shape_driver"], g["shape_max"], g["shape_kind"]))


rows = []
for (p, d), g in m.groupby(["planet", "det"], observed=True, sort=False):
    v = g[g["in_verdict"]]
    c = v[v["adds_freedom"].eq(False)]
    sh, sc = v.loc[v["shape_max"].idxmax()], c.loc[c["shape_max"].idxmax()]
    ev, ec = v.loc[v["err_change"].abs().idxmax()], c.loc[c["err_change"].abs().idxmax()]
    rows.append(dict(
        planet=p, det=d, med_err_ppm=g["med_err_ppm"].iloc[0],
        worst_shape_alt=sh["alternative"], worst_shape=sh["shape_max"], worst_shape_driver=sh["shape_driver"],
        worst_shape_kind=sh["shape_kind"], worst_err_alt=ev["alternative"], worst_err_change=ev["err_change"],
        core_worst_shape_alt=sc["alternative"], core_worst_shape=sc["shape_max"], core_worst_shape_driver=sc["shape_driver"],
        core_worst_shape_kind=sc["shape_kind"], core_worst_err_alt=ec["alternative"], core_worst_err_change=ec["err_change"],
        shape_fail_list=tag(v[v["shape_fail"]]), err_fail_list=";".join(
            f"{a}[{x:+.2f}]" for a, x in zip(v.loc[v["err_fail"], "alternative"], v.loc[v["err_fail"], "err_change"])),
        core_shape_fail_list=tag(c[c["shape_fail"]]), core_err_fail_list=";".join(c.loc[c["err_fail"], "alternative"]),
        extras_shape_ge_0p3=tag(g[g["in_verdict"].eq(False) & g["shape_fail"]]),
        disfavoured=";".join(g.loc[g["disfavoured_by_data"], "alternative"]),
        headline_verdict="SENSITIVE" if (v["shape_fail"].any() or v["err_fail"].any()) else "ROBUST",
        core_verdict="SENSITIVE" if (c["shape_fail"].any() or c["err_fail"].any()) else "ROBUST"))
s = pd.DataFrame(rows)
s.to_csv(f"{HERE}/results/summary_verdicts.csv", index=False)
pd.set_option("display.width", 260, "display.max_columns", 40, "display.max_colwidth", 200)
print(s[["planet", "det", "headline_verdict", "worst_shape_alt", "worst_shape", "worst_shape_driver", "worst_shape_kind",
         "worst_err_alt", "worst_err_change", "core_verdict", "core_worst_shape_alt", "core_worst_shape",
         "core_worst_shape_kind", "core_worst_err_change"]].round(3).to_string())
print()
print(s[["planet", "det", "core_shape_fail_list", "shape_fail_list", "extras_shape_ge_0p3", "disfavoured"]].to_string())
print()
c = m[m["in_verdict"]]
print(c.pivot_table(index=["planet", "det"], columns="alternative", values="shape_max", observed=True).round(2).T.to_string())
print()
print(c.pivot_table(index=["planet", "det"], columns="alternative", values="err_change", observed=True).round(2).T.to_string())
