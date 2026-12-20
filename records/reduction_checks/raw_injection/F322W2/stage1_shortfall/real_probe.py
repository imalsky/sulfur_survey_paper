"""Whole ramps of the injected columns times f after dark_current (variant real): sum(rate_real - rate_orig) over
sum((f-1) rate_orig) on the injected rows with a rate in both; no background enters."""

import sys
import numpy as np

src = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/analyze.py").read()
sys.argv = [sys.argv[0], "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work", "real"]
exec(src.split('print("pixels without')[0])
num = den = 0.0
core_n = core_d = 0.0
for j, c in enumerate(col):
    g = GOOD[:, inj[j], c]
    d = np.where(g, _r1[:, inj[j], c].astype(np.float64) - _r0[:, inj[j], c], 0)
    e = np.where(g, (fu[:, j] - 1)[:, None] * _r0[:, inj[j], c].astype(np.float64), 0)
    num += d.sum()
    den += e.sum()
    k = np.abs(np.flatnonzero(inj[j]) - trace[j]) <= 2
    core_n += d[:, k].sum()
    core_d += e[:, k].sum()
print(
    f"real: whole-ramp multiply after dark, recovered over intended {num / den:.7f} (rows within 2 of the trace "
    f"{core_n / core_d:.7f})"
)
