"""Start-of-visit ramp: depth of the blue bins (ours and the record's LCs, same fit) as the start is trimmed, with
and without the ramp, and with r1 bounds 1-500; and the light-curve ratio ours / record in the first hour.
"""

import numpy as np
import pandas as pd

import lcfit as L

t, d, e, k, ld_o, ex = L.ours()
tr, dr, er, kr, mod = L.record()
Fo, Fr = L.Fitter(t), L.Fitter(tr)
t1 = t[k[0]][0]
B = range(8)
rows = []
for label, kw in [
    ("ramp 5-100 (driver)", {}),
    ("ramp 1-500", dict(r1_bounds=(1.0, 500.0))),
    ("no ramp", dict(ramp=False)),
    ("ramp, trim 30 min", dict(tmin=t1 + 30 / 1440)),
    ("ramp, trim 60 min", dict(tmin=t1 + 60 / 1440)),
    ("no ramp, trim 60 min", dict(ramp=False, tmin=t1 + 60 / 1440)),
    ("no ramp, trim 120 min", dict(ramp=False, tmin=t1 + 120 / 1440)),
]:
    for i in B:
        a = Fo.fit(d[i], e[i], k[i], ld_o[i], **kw)
        b = Fr.fit(dr[i], er[i], kr[i], ld_o[i], **kw)
        rows.append(dict(setup=label, ch=i, ours=a["depth"], rec=b["depth"]))
    print(label, flush=True)
o = pd.DataFrame(rows)
o.to_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/exp7_ramp.csv", index=False)
base = o[o.setup == "ramp 5-100 (driver)"].set_index("ch")
print("depth change from the driver setup, ppm (ours | record LCs) and ours - record")
for s in o.setup.unique():
    x = o[o.setup == s].set_index("ch")
    print(
        f"{s:24s}",
        " ".join(
            f"{x.ours[i] - base.ours[i]:+5.0f}|{x.rec[i] - base.rec[i]:+5.0f}|{x.ours[i] - x.rec[i]:+4.0f}" for i in B
        ),
    )
# ratio of light curves, first hour vs the rest (normalised)
idx = np.abs(tr[:, None] - t[None, :]).argmin(axis=1)
for i in B:
    ro = d[i][idx] / np.nanmedian(d[i][idx])
    rr = dr[i] / np.nanmedian(dr[i])
    q = ro / rr
    g = kr[i] & k[i][idx]
    early = g & (tr < tr[g][0] + 60 / 1440)
    late = g & (tr >= tr[g][0] + 60 / 1440)
    print(
        f"ch{i}: ours/record, first hour minus rest {(np.nanmean(q[early]) - np.nanmean(q[late])) * 1e6:+.0f} ppm "
        f"(+- {np.nanstd(q[late]) / np.sqrt(early.sum()) * 1e6:.0f})"
    )
