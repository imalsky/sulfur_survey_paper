"""Summarise beta.py logs of science-bin light curves: one row per visit and detector.

usage: channel_summary.py OUT_CSV LOG...   (each log is beta.py's output for one detector, named PLANET_DET.log)
Columns: bins, the median and the largest of the bins' median beta, the bin of the largest, and the bins whose
median beta is above the 99th percentile of their own shuffled residuals (about 1 in 100 by chance).
"""

import csv
import pathlib
import re
import sys

import numpy as np

LINE = re.compile(r"_ch(\d+)\.txt: (\d+) points.*median ([\d.]+); null 99% ([\d.]+)")

rows = []
for log in sys.argv[2:]:
    found = [LINE.search(line) for line in pathlib.Path(log).read_text().splitlines()]
    if not found or None in found:
        raise ValueError(f"{log}: a line is not a beta.py result")
    channel = np.array([int(m.group(1)) for m in found])
    beta = np.array([float(m.group(3)) for m in found])
    null = np.array([float(m.group(4)) for m in found])
    planet, det = pathlib.Path(log).stem.rsplit("_", 1)
    rows.append(
        {
            "planet": planet,
            "detector": det,
            "bins": beta.size,
            "median_beta": f"{np.median(beta):.3f}",
            "largest_beta": f"{beta.max():.2f}",
            "channel_of_largest": int(channel[beta.argmax()]),
            "bins_above_null_99": int(np.sum(beta > null)),
        }
    )
with open(sys.argv[1], "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
