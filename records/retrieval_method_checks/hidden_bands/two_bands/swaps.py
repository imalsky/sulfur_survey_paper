"""Write the data sets of the published-spectrum tests: swaps.npz, name -> depths, name_cov -> errors.  python swaps.py  (petitRADTRANS python)"""

import json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.argv = ["hide.py", "1", "unused"]
import hide as H

sets, seen = {}, []
for line in (HERE.parent / "jobs1.jsonl").read_text().splitlines():
    j = json.loads(line)
    key = {k: j[k] for k in ("data", "without", "survey_noise") if k in j}
    if j["cloud"] != "mie" or key in seen or not key:
        continue
    seen.append(key)
    H.B.Y, H.B.COV = H.swap(j.get("data", {}))
    f = H.B.Fit(
        {"free": {"CS2": -5.6}, "without": j.get("without", [])}
        | ({} if j.get("survey_noise") else {"miri_noise": H.NOISE})
    )
    cov = f.errors.copy()
    if "MIRI" in j.get("data", {}):  # a published spectrum has its own errors
        m = H.B.MIRI
        cov[np.ix_(m, m)] = H.B.COV[np.ix_(m, m)]
    out = np.isin(H.G, j.get("without", []))
    cov[out], cov[:, out] = 0, 0
    cov[out, out] = 1.0
    name = json.dumps(key)
    sets[name], sets[name + " cov"] = H.B.Y.copy(), cov
np.savez(HERE / "swaps.npz", **sets)
print(*seen, sep="\n")
