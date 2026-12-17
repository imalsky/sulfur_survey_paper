"""Append central-difference job pairs at a new step to a job list (existing ids are kept).

Usage: add_jobs.py JOBS_JSON PARAM FRAC [FRAC ...]   (FRAC in posterior sd)
"""

import json
import sys
from pathlib import Path

import numpy as np

p = Path(sys.argv[1])
spec = json.loads(p.read_text())
name, fracs = sys.argv[2], [float(f) for f in sys.argv[3:]]
j0 = spec["names"].index(name)
th0 = np.asarray(spec["jobs"][0]["theta"])
sd = spec["post_sd"][j0]
for f in fracs:
    for sg in (+1, -1):
        th = th0.copy()
        th[j0] += sg * f * sd
        i = len(spec["jobs"])
        spec["jobs"].append(
            {
                "id": i,
                "label": f"{name} {sg * f:+.2f}sd",
                "theta": th.tolist(),
                "dlnM_all": 0.0,
                "param": name,
                "delta": sg * f * sd,
            }
        )
        print(i, spec["jobs"][-1]["label"])
p.write_text(json.dumps(spec, indent=1))
