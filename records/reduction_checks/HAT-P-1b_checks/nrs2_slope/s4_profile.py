"""Step 4: where along NRS2 the difference sits, the published error asymmetry, and a wavelength-shift check.

usage: s4_profile.py   (writes logs/s4_profile.log)
"""

import sys

import numpy as np

sys.path.insert(
    0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope"
)
import fitlib as fl  # noqa: E402

log = open(fl.HERE / "logs" / "s4_profile.log", "w")


def say(*a):
    print(*a)
    print(*a, file=log)


prod = fl.production()
w = prod.wave.to_numpy()
refs = {c: fl.reference("NRS2", c) for c in ("EurTD", "FireTD", "TswTD")}
for c, (_, d, e) in refs.items():
    s = fl.bar_slope(w, prod.d.to_numpy(), prod.e.to_numpy(), d, e)
    q = [f"{x.mean():+.0f}" for x in np.array_split(s["diff"], 4)]
    say(f"ours minus {c} after the offset, mean in four quarters blue to red (ppm): {' '.join(q)}")
_, dF, eF = refs["FireTD"]
_, dT, eT = refs["TswTD"]
_, dE, eE = refs["EurTD"]
avg = 0.5 * (dF + dT)
s = fl.bar_slope(w, prod.d.to_numpy(), prod.e.to_numpy(), avg, 0.5 * (eF + eT))
say(f"ours minus mean(FIREFLy, Tswift): slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f})")
s = fl.bar_slope(w, dE, eE, avg, 0.5 * (eF + eT))
say(
    f"Eureka! (published) minus mean(FIREFLy, Tswift): slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} "
    f"({s['n_sigma']:.2f})"
)
_, d_raw, _ = fl.reference("NRS2", "EurTD_raw")
rows = []
for line in open(fl.HERE / "aj_unpacked" / "dbf2.txt"):
    p = line.split()
    if len(p) == 9 and p[0][0].isdigit() and "." in p[0]:
        rows.append([float(x) for x in p])
a = np.array(rows)
a2 = a[a[:, 0] > 3.77]
asym = a2[:, 4] - a2[:, 3]
say(
    f"published Eureka! NRS2 errors: lower median {np.median(a2[:, 3]):.0f}, upper {np.median(a2[:, 4]):.0f}, "
    f"upper minus lower mean {asym.mean():+.2f} ppm, range {asym.min():+.0f}..{asym.max():+.0f}"
)
say(
    f"published Eureka! NRS2 error over ours: median {np.median(eE / prod.e):.3f}; FIREFLy {np.median(eF / prod.e):.3f}; "
    f"Tswift {np.median(eT / prod.e):.3f}"
)
# wavelength shift of the reference by interpolation, +-0.01 um
for sh in (-0.01, -0.005, 0.0, 0.005, 0.01):
    ds = np.interp(w, w + sh, dE)
    m = (w > w.min() + 0.011) & (w < w.max() - 0.011)
    s = fl.bar_slope(w[m], prod.d.to_numpy()[m], prod.e.to_numpy()[m], ds[m], eE[m])
    say(f"reference shifted {sh:+.3f} um: slope {s['slope']:+.1f} ({s['n_sigma']:.2f}), med {s['med_abs']:.3f}")
log.close()
