"""Their fixed q1, q2 (poly-shifted MPS2 file) against our MPS-ATLAS set 1 q's and our free-LD LSQ q's.

Checks the stated form (Sec. 3.7: a cubic offset in wavelength on q1 only) and whether our data's free q1
follow their shifted q1 or our model's.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib80 as F  # noqa: E402

LOG = Path(__file__).resolve().parent / "logs"
lc = F.load()
n = len(lc["wave_low"])
w = 0.5 * (lc["wave_low"] + lc["wave_hi"])
q_th, _ = F.their_ld()
q_th = q_th[:n]
q_ou = F.u_to_q(lc["ld_quad"])
free = pd.read_csv(LOG / "case_ld_free.csv")
dq1 = q_th[:, 0] - q_ou[:, 0]
dq2 = q_th[:, 1] - q_ou[:, 1]
x = w - w.mean()
for name, d in (("q1 theirs - ours", dq1), ("q2 theirs - ours", dq2)):
    for deg in (1, 3):
        c = np.polyfit(x, d, deg)
        print(
            f"{name}: mean {d.mean():+.4f}, ends {d[0]:+.4f} / {d[-1]:+.4f}; deg {deg} fit rms "
            f"{np.std(d - np.polyval(c, x)):.5f}, slope term {c[-2]:+.4f} per um"
        )
print(
    "relative q1 shift: mean %.3f, first %.3f, last %.3f"
    % ((dq1 / q_ou[:, 0]).mean(), dq1[0] / q_ou[0, 0], dq1[-1] / q_ou[-1, 0])
)
# Our free fit: q1 against both tables (unweighted line, since the LSQ q errors are not kept)
for name, ref in (("their shifted q1", q_th[:, 0]), ("our MPS set 1 q1", q_ou[:, 0])):
    d = free.q1.to_numpy() - ref
    print(
        f"free-fit q1 - {name}: median {np.median(d):+.4f}, line slope {np.polyfit(x, d, 1)[0]:+.4f} per um, "
        f"bins above {np.mean(d > 0):.2f}"
    )
for name, ref in (("their q2", q_th[:, 1]), ("our q2", q_ou[:, 1])):
    d = free.q2.to_numpy() - ref
    print(f"free-fit q2 - {name}: median {np.median(d):+.4f}")
pd.DataFrame(
    {
        "wave": w,
        "q1_ours": q_ou[:, 0],
        "q2_ours": q_ou[:, 1],
        "q1_theirs": q_th[:, 0],
        "q2_theirs": q_th[:, 1],
        "q1_free": free.q1,
        "q2_free": free.q2,
    }
).to_csv(LOG / "ld_shape.csv", index=False)
