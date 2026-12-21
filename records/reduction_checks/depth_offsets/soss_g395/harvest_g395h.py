"""Offset change of each traced case of records/.../g395h_slope (NRS1) against its base, on current bar weights."""
import glob
import os

import numpy as np
import pandas as pd

import mylib as M

v = M.load("WASP-107b_G395H", "nrs1")
G = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope/logs"
base = pd.read_csv(f"{G}/case_base_nrs1.csv")
assert np.allclose(base.wave, v["wave"], atol=1e-4), "bins differ"
db = base.d.to_numpy() / 1e6
print(f"traced base offset {M.bar_offset(db, v):+.1f}; current lsq base {M.bar_offset(v['d_lsq'], v):+.1f}; "
      f"traced base minus current lsq (mean, err, median): {M.delta(db, v['d_lsq'], v)}")
for f in sorted(glob.glob(f"{G}/case_*_nrs1.csv")):
    c = pd.read_csv(f)
    if len(c) != len(db):
        print(os.path.basename(f), "n differs", len(c))
        continue
    d = c.d.to_numpy() / 1e6
    m, e, med = M.delta(d, db, v)
    print(f"{os.path.basename(f)[5:-9]:30s} offset {M.bar_offset(d, v):+7.1f}  change {m:+7.1f} +- {e:4.1f}  "
          f"median change {med:+7.1f}")
