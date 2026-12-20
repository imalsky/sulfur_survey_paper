"""Record LCs through our Stage 5 with the record's free limb darkening (ld) and free ramp rate (ldr1), vs published."""

import sys

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline")
import compare  # noqa: E402
import reduce  # noqa: E402

compare.MIN_CHAIN_OVER_TAU = 0.0  # diagnostic only: the ldr1 chains are 12-20 autocorrelation times in 8 channels

M = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/build_modes/miri/"
s = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")
kept = s["nsteps"] - s["nburn"]
keys = (
    "offset_ppm",
    "median_abs_resid_sigma",
    "fraction_beyond_2sigma",
    "median_error_ratio_ours_over_published",
    "slope_ppm_per_um",
    "slope_over_scaled_err",
    "chi2_per_dof_about_line",
)
for name, top, pub in (
    ("record LCs, our fit, LD free, vs published", M + "reffit_ld", s["pub_file"]),
    ("record LCs, our fit, LD and ramp rate free, vs published", M + "reffit_ldr1", s["pub_file"]),
    (
        "ours vs record LCs through our fit (LD fixed)",
        reduce.topdir_of("WASP-39b_MIRI_LRS"),
        M + "reffit_as_reference.csv",
    ),
):
    g = compare.group_bar(reduce.Path(top), "mirimage", pub, s["nwalkers"], kept, s["fit_band_um"])
    print(
        name,
        {k: round(g[k], 3) for k in keys},
        "pass" if g["pass"] else "FAIL",
        [k for k, v in g["checks"].items() if not v],
    )
