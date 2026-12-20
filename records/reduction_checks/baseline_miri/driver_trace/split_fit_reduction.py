"""Split the MIRI pass-bar failure: ours vs published, record LCs through our fit vs published, ours vs that fit."""

import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline")
import compare  # noqa: E402
import reduce  # noqa: E402

M = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/build_modes/miri")
s = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")
kept = s["nsteps"] - s["nburn"]
ours_dir, ref_dir = reduce.topdir_of("WASP-39b_MIRI_LRS"), M / "reffit_topdir"
ref = compare.fitted_rp(ref_dir, "mirimage", "pub", s["nwalkers"], kept)
ref_csv = M / "reffit_as_reference.csv"
pd.DataFrame(
    {
        "wave": 0.5 * (ref["wave_low"] + ref["wave_hig"]),
        "wave_low": ref["wave_low"],
        "wave_hig": ref["wave_hig"],
        "rp/rs": ref["rp"],
        "rp/rs_err_low": ref["err_lo"],
        "rp/rs_err_hih": ref["err_hi"],
    }
).to_csv(ref_csv)
keys = (
    "offset_ppm",
    "median_abs_resid_sigma",
    "fraction_beyond_2sigma",
    "median_error_ratio_ours_over_published",
    "slope_ppm_per_um",
    "slope_over_scaled_err",
    "chi2_per_dof_about_line",
    "median_scatter_mult",
)
for name, top, pub in (
    ("ours vs published", ours_dir, s["pub_file"]),
    ("record LCs through our Stage 5 vs published", ref_dir, s["pub_file"]),
    ("ours vs record LCs through our Stage 5", ours_dir, str(ref_csv)),
):
    g = compare.group_bar(top, "mirimage", pub, s["nwalkers"], kept, s["fit_band_um"])
    print(
        name,
        {k: round(g[k], 3) for k in keys},
        "pass" if g["pass"] else "FAIL",
        [k for k, v in g["checks"].items() if not v],
    )
o = compare.fitted_rp(ours_dir, "mirimage", "pub", s["nwalkers"], kept)
p = pd.read_csv(s["pub_file"]).iloc[:20]
d = lambda rp: rp**2 * 1e6  # noqa: E731
print("bin um | published | record LCs, our fit | ours | ours - reffit | reffit - published (ppm; errors pub/ref/ours)")
for i in range(len(o)):
    print(
        f"{0.5 * (o['wave_low'][i] + o['wave_hig'][i]):.3f} {d(p['rp/rs'][i]):7.0f} {d(ref['rp'][i]):7.0f} "
        f"{d(o['rp'][i]):7.0f} {d(o['rp'][i]) - d(ref['rp'][i]):+6.0f} {d(ref['rp'][i]) - d(p['rp/rs'][i]):+6.0f} | "
        f"{2e6 * p['rp/rs'][i] * p['rp/rs_err_low'][i]:4.0f} "
        f"{1e6 * ref['rp'][i] * (ref['err_lo'][i] + ref['err_hi'][i]):4.0f} "
        f"{1e6 * o['rp'][i] * (o['err_lo'][i] + o['err_hi'][i]):4.0f}"
    )
