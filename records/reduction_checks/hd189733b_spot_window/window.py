"""HD 189733b F322W2 (1633/4) spot window: Fu et al. 2024 analysis D's integrations 6500-7200 in BMJD_TDB.

usage: window.py WHTLT_ECSV ZENODO_WL_TXT
The MAST white-light table gives every integration's mid-time (BJD_TDB less 2400000.5, as Eureka! reads them from
the same INT_TIMES table). Integrations are counted from 0, as Eureka!'s manual_clip counts them; the window's
edges are put halfway between integrations, so a timing difference under half an integration moves nothing. The
Zenodo white-light curve of Fu et al. (hours from its first integration) is the cross-check of count and cadence.
"""

import sys

import numpy as np
from astropy.table import Table

FIRST, LAST = 6500, 7200  # Fu et al. 2024, Methods, analysis D: "mask-out integrations 6500-7200"
SECONDS_PER_DAY = 86400.0

t = np.asarray(Table.read(sys.argv[1], format="ascii.ecsv")["BJD_TDB"], dtype=np.float64)
hours = np.loadtxt(sys.argv[2], usecols=0)
cadence_s = np.median(np.diff(t)) * SECONDS_PER_DAY
print(f"MAST: {t.size} integrations, first {t[0]:.6f} BMJD_TDB, cadence {cadence_s:.4f} s")
print(
    f"Zenodo white-light curve of Fu et al.: {hours.size} integrations, cadence "
    f"{np.median(np.diff(hours)) * 3600:.4f} s; its elapsed times less ours: max "
    f"{np.max(np.abs((hours / 24 - (t[: hours.size] - t[0])) * SECONDS_PER_DAY)):.3f} s"
)
if t.size != hours.size:
    raise SystemExit("the two time series hold different numbers of integrations")
start = 0.5 * (t[FIRST - 1] + t[FIRST])
end = 0.5 * (t[LAST] + t[LAST + 1])
inside = np.flatnonzero((t >= start) & (t <= end))
print(f"integration {FIRST}: {t[FIRST]:.6f}, integration {LAST}: {t[LAST]:.6f}")
print(f"window (edges halfway between integrations): start_bmjd = {start:.6f}, end_bmjd = {end:.6f}")
print(f"render_s5's rule (t >= start) & (t <= end) keeps integrations {inside[0]}-{inside[-1]} ({inside.size}) inside")
print(
    f"duration {(t[LAST] - t[FIRST]) * 24 * 60:.1f} min; counted from 1, both edges would move one integration "
    f"({cadence_s:.1f} s) earlier"
)
