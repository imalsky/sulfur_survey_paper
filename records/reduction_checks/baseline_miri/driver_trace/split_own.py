"""Our own pub light curves through our Stage 5 with the ramp rate free per channel (LD fixed), vs published."""

import pathlib
import sys

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline")
import compare  # noqa: E402
import reduce  # noqa: E402

s = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")
kept = s["nsteps"] - s["nburn"]
top = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/build_modes/miri/ownfit_r1")
compare.MIN_CHAIN_OVER_TAU = 0.0  # read even if short; the shortest chain is printed
g = compare.group_bar(top, "mirimage", s["pub_file"], s["nwalkers"], kept, s["fit_band_um"])
print(
    {k: round(v, 3) for k, v in g.items() if isinstance(v, float)},
    "pass" if g["pass"] else "FAIL",
    [k for k, v in g["checks"].items() if not v],
)
