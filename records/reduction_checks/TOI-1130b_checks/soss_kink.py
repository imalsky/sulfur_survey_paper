"""TOI-1130b SOSS (3385/4): the integration of the 'kink' Barat et al. 2026 date to about MJD 60546.56.

usage: PYTHONPATH=code/reduction_pipeline python -s soss_kink.py WHTLT_ECSV  (white_fit.step_sigma, the driver's screen)
The MAST white-light table (records/reduction_checks/hd189733b_spot_window/fetch_whtlt.py 3385 4) gives each
integration's mid-time in BJD_TDB (less 2400000.5) and UTC. The paper gives no time system; exoTEDRF, their
pipeline, writes BMJD_TDB. The table's order-1 white flux is screened with the driver's step statistic near that time.
"""

import sys

import numpy as np
from astropy.table import Table

import white_fit

KINK_MJD = 60546.56  # Barat et al. 2026, Appendix B.2: "a 'kink' around 60546.56 MJD"
HALF_WIDTH_D = 0.01  # the precision of the quoted time

table = Table.read(sys.argv[1], format="ascii.ecsv")
bmjd, utc = (np.asarray(table[k], dtype=np.float64) for k in ("BJD_TDB", "MJD_UTC"))
flux = np.asarray(table["whitelight_flux_order_1"], dtype=np.float64)
print(f"{bmjd.size} integrations, cadence {np.median(np.diff(bmjd)) * 86400:.3f} s, first {bmjd[0]:.5f} BMJD_TDB")
for name, t in (("BMJD_TDB", bmjd), ("MJD_UTC", utc)):
    lo, hi = np.searchsorted(t, [KINK_MJD - HALF_WIDTH_D, KINK_MJD + HALF_WIDTH_D])
    print(
        f"{KINK_MJD} read as {name}: nearest integration {int(np.argmin(np.abs(t - KINK_MJD)))} "
        f"(+-{HALF_WIDTH_D} d: integrations {lo}-{hi - 1})"
    )
sigma = white_fit.step_sigma(flux / np.median(flux))
lo, hi = np.searchsorted(bmjd, [KINK_MJD - HALF_WIDTH_D, KINK_MJD + HALF_WIDTH_D])
i = lo + int(np.nanargmax(sigma[lo:hi]))
print(
    f"largest step statistic of the MAST order-1 white light within +-{HALF_WIDTH_D} d (BMJD_TDB): {sigma[i]:.1f} at "
    f"integration {i}; the driver's residual screen stops at {white_fit.RESIDUAL_SIGMA}"
)
