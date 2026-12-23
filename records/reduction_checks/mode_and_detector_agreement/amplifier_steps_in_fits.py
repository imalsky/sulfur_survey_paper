"""Jumps at NIRCam's amplifier edges inside the finished retrievals, and the shift when a jump is taken out of the data.

Each row of a run gets two free jumps in F322W2, at 2.893 and 3.391 um, with a normal prior of 150 ppm, integrated
over with the detector offsets and the reference radius; the rows are reweighted. The offsets' +-600 ppm limits are left
out of the ratio. Shifts are in posterior standard deviations; the rule for trusting them is the one of shift.py.
Usage, from the vulcan-retrieval root with JAX_PLATFORMS=cpu: python <this file>
"""

import sys
from argparse import Namespace

import numpy as np

sys.path.insert(0, "scratch/survey_checks")
import spotcube
from correct import smooth
from hfit import conditional

EDGES_UM = (2.893, 3.391)
PRIOR = 150e-6
PARAMETERS = {"O/H": "lnZ", "C/O": "c_o", "S/O": "s_o"}
CASES = {  # run, and the jumps (ppm) taken out of the data
    "gj3470b_full": ((32, -23), (32, 0)),
    "hd189733b_wide+hd189733b_more": ((-25, 1), (34, 0), (17, 0)),
    "wasp80b_full": ((72, -21), (67, 0), (34, 0)),
    "hd209458b_all_nautilus_partial2": (),  # not finished: the jumps only
}


def marginal(run, steps: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return per row ln L over offsets, radius and steps, and the mean and variance of the steps."""
    weight, count = run.sig**-2.0, len(steps)
    design = np.array([(run.g == g).astype(float) for g in run.groups if g != run.ref] + steps)
    prior = np.diag([0.0] * (len(design) - count) + [PRIOR**-2.0] * count)
    inverse = np.linalg.inv((design * weight) @ design.T + prior)
    miss, tangent = run.d - run.mu, 2 * run.mu + run.h
    a, b = (miss * weight) @ design.T, (tangent * weight) @ design.T
    rr = (miss**2 * weight).sum(1) - ((a @ inverse) * a).sum(1)
    rt = (miss * tangent * weight).sum(1) - ((a @ inverse) * b).sum(1)
    tt = (tangent**2 * weight).sum(1) - ((b @ inverse) * b).sum(1)
    radius = rt / tt
    log_l = -0.5 * (rr - rt * radius + np.log(tt)) + 0.5 * np.linalg.slogdet(inverse)[1] - count * np.log(PRIOR)
    mean = ((a - radius[:, None] * b) @ inverse)[:, len(design) - count :]
    slope = (b @ inverse)[:, len(design) - count :]
    return log_l, mean, np.diag(inverse)[len(design) - count :] + slope**2 / tt[:, None]


def normal(log_w: np.ndarray) -> tuple[np.ndarray, float]:
    """Return smoothed, normalised weights and the Pareto k."""
    good = np.isfinite(log_w)
    smoothed, k = smooth(log_w[good])
    w = np.zeros(len(log_w))
    w[good] = np.exp(smoothed)
    return w, k


for name, cases in CASES.items():
    run, old = spotcube.load(name, Namespace(data=None, add=[], soss=False))
    low, high, data = run.obs["wl_lo"], run.obs["wl_hi"], run.d.copy()
    nircam = run.g == "F322W2"
    step = [nircam * np.clip((high - edge) / (high - low), 0, 1) for edge in EDGES_UM]
    base = np.log(run.iw) + conditional(run)[0] - old
    before = normal(base)[0]
    rows = 1 / (run.iw**2).sum()
    log_l, mean, var = marginal(run, step)
    ratio = log_l - marginal(run, [])[0]
    w, k = normal(base + ratio)
    centre = w @ mean
    error = np.sqrt(w @ (var + (mean - centre) ** 2))
    print(f"{name}: depth {data[nircam].mean() * 1e6:.0f} ppm, median error {np.median(run.sig[nircam]) * 1e6:.0f}")
    jumps = ", ".join(f"{c * 1e6:+.0f} +- {e * 1e6:.0f}" for c, e in zip(centre, error, strict=True))
    print(f"  free jumps {jumps} ppm; effective rows {1 / (w**2).sum():.0f} of {rows:.0f}, k {k:.2f}")
    for jump in cases:
        run.d = data - 1e-6 * (jump[0] * step[0] + jump[1] * step[1])
        w, k = normal(np.log(run.iw) + conditional(run)[0] - old)
        left, shifts = 1 / (w**2).sum(), []
        for label, parameter in PARAMETERS.items():
            x = run.th[:, run.names.index(parameter)]
            start = before @ x
            shifts.append(f"{label} {(w @ x - start) / np.sqrt(before @ (x - start) ** 2):+.2f}")
        trusted = left >= 500 and left / rows >= 0.2 and k <= 0.7
        print(
            f"  {jump[0]:+d} and {jump[1]:+d} ppm taken out: {', '.join(shifts)} sigma; effective rows {left:.0f},",
            end=" ",
        )
        print(f"k {k:.2f}: {'passes' if trusted else 'FAILS'} the rule")
