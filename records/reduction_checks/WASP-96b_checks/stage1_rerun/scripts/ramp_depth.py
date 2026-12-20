"""Transit depth from the aperture-summed ramps (ramp_sums.py output) with several slope estimators.

usage: ramp_depth.py RAMP_SUMS_NPZ
Prints the white depth (paper orbit, white Stagger quadratic LD, linear baseline; measure.py) of: the uniform
least-squares slope over all groups; the endpoint difference (last minus first group); the difference of group g
and group 0 for several g; and slopes over group ranges. For S_lin (after linearity) and S_raw (before).
"""

import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/scripts")
import measure as M  # noqa: E402

d = np.load(sys.argv[1])
t = d["time"]
u = M.stagger_quad([2.87], [3.72])[0]
nomask = np.zeros(t.size, bool)


def dep(f):
    return M.fit(t, f, nomask, u)


def ols(S, g0, g1):
    g = np.arange(g0, g1)
    x = g - g.mean()
    return (S[:, g0:g1] * x).sum(axis=1) / (x * x).sum()


print(
    "npix",
    int(d["npix"]),
    "median peak DN (last-first) of used pixels",
    float(np.median(d["peak_dn"])),
    "max",
    float(np.max(d["peak_dn"])),
)
for name in ("S_lin", "S_raw"):
    S = d[name]
    n = S.shape[1]
    print(f"== {name}")
    print(f"  uniform OLS slope, groups 0-{n - 1}: {dep(ols(S, 0, n)):.1f}")
    print(f"  uniform OLS slope, groups 1-{n - 1}: {dep(ols(S, 1, n)):.1f}")
    print(f"  last - first: {dep(S[:, -1] - S[:, 0]):.1f};  last - group 1: {dep(S[:, -1] - S[:, 1]):.1f}")
    for g in (2, 4, 8, 16, 32, 64, 96, 127):
        print(
            f"  group {g:3d} - group 0: {dep(S[:, g] - S[:, 0]):9.1f}   group {g:3d} - group 1: "
            f"{dep(S[:, g] - S[:, 1]) if g > 1 else float('nan'):9.1f}"
        )
    for a, b in ((0, 32), (32, 64), (64, 96), (96, 128)):
        print(f"  OLS slope groups {a}-{b - 1}: {dep(ols(S, a, b)):.1f}")
