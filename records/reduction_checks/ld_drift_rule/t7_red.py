"""Stagger shape amplitude in the 3.8-5.2 um detectors with the flagged ones left out."""
import glob
import re

import numpy as np

q = []
for f in glob.glob("t3b_[0-3].log"):
    for ln in open(f):
        m = re.search(r"^(\S+)\s+(\S+).*stag A \S+ shape-only ([+-][\d.]+)\+-([\d.]+)", ln)
        if m and ("F444W" in m[1] or m[2] == "nrs2") and m[1] not in ("WASP-80b_F444W", "WASP-107b_F444W", "WASP-107b_G395H"):
            q.append((float(m[3]), float(m[4])))
q = np.array(q)
w = q[:, 1] ** -2
print(len(q), "detectors", (w * q[:, 0]).sum() / w.sum(), "+-", w.sum() ** -0.5)
