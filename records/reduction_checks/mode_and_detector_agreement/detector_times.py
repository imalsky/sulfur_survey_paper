"""Compare the mid-transit times and the time stamps of NRS1 and NRS2 on each G395H visit.

If the stamps were right, the two mid-transit times would agree. If the detectors really read together and the stamps
differ, the mid-transit times would differ by the stamp offset. Run from the top of the repository.
"""

import json
from pathlib import Path

import h5py
import numpy as np

OURS = Path("data/inhouse_reductions")
VISITS = "WASP-39b HAT-P-26b WASP-15b HAT-P-30b WASP-96b TOI-1130b NGTS-2b HAT-P-1b WASP-107b_G395H".split()
DAY_S = 86400.0

chi2_right = chi2_offset = 0.0
for visit in VISITS:
    stamps, centre, error = [], [], []
    detectors = json.loads((OURS / visit / "orbit.json").read_text())["detectors"]
    for name in ("nrs1", "nrs2"):
        path = sorted((OURS / visit / name).glob("Stage4_sci/*/*/S4_*_LCData.h5"))[-1]
        with h5py.File(path) as file:
            stamps.append(file["time"][:].astype(float))
        fit = detectors[name]["estimates"]["t0"]
        centre.append(detectors[name]["t0_bmjd"])
        error.append((fit["err_lo"] + fit["err_hi"]) / 2)
    offset = (stamps[0] - stamps[1]) * DAY_S
    in_transit = offset[np.argmin(abs(stamps[0] - centre[0]))]
    delta, sigma = (centre[0] - centre[1]) * DAY_S, np.hypot(*error) * DAY_S
    chi2_right += (delta / sigma) ** 2
    chi2_offset += ((delta - in_transit) / sigma) ** 2
    print(f"{visit}: t0 NRS1-NRS2 {delta:+.1f} +- {sigma:.1f} s, stamps {in_transit:+.2f} s")
    print(f"  stamp offset over the visit {offset.min():+.2f} to {offset.max():+.2f} s")
print(
    f"chi2 of {len(VISITS)} visits: {chi2_right:.1f} for equal t0, {chi2_offset:.1f} if t0 differs by the stamp offset"
)
