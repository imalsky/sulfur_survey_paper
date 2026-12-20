"""A real 1 % change through NFRAMES 2 averaging: each frame read is nonlinear, the group is the average of two raw
reads, jwst linearizes the average (stcal linearity, group path). Brightest injected pixels, CRDS polynomial."""

import sys
import numpy as np
from pathlib import Path
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/raw_injection")
from inject_uncal import _poly, invert_linearity, linearity_coeffs

head = fits.getheader(
    "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work/orig/uncal/jw01274002001_04103_00001-seg009_nrcalong_uncal.fits"
)
lin, _ = linearity_coeffs(
    Path("/scratch/imalsky/crds_cache/references/jwst/nircam/jwst_nircam_linearity_0052.fits"), head
)
TF = 0.34061
t = TF * np.arange(1, 9)  # frame reads after the reset
for r, c, rate in ((35, 1000, 6723.0), (35, 800, 9000.0), (34, 1000, 5982.0)):
    co = lin[:, r, c][:, None]

    def fit(F):
        q = F * t
        raw, ok = invert_linearity(co[:, None, None, :] if False else co, q[None, None, :], q[None, None, :])
        raw = raw.ravel()
        grp = raw.reshape(4, 2).mean(axis=1)  # on-board average of two frames
        L = _poly(co, grp)[0].ravel()
        tg = TF * (2 * np.arange(4) + 1.5)
        cds = (L[-1] - L[0]) / (tg[-1] - tg[0])
        return cds, np.polyfit(tg, L, 1)[0]

    a, b = fit(rate), fit(0.99 * rate)
    print(
        f"pixel ({r},{c}) {rate:.0f} DN/s, fluence {rate * t[-1]:.0f} DN: CDS rate {a[0]:.3f}, change ratio CDS "
        f"{(b[0] - a[0]) / (-0.01 * a[0]):.7f}, OLS {(b[1] - a[1]) / (-0.01 * a[1]):.7f}; rate bias {a[0] / rate - 1:.2e}"
    )
