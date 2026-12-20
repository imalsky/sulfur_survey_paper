"""Frame-averaging effect on a real 1 % change for every pixel within 9 rows of the trace (the aperture), each at its
own median in-transit rate and CRDS polynomial; rate-weighted (box-sum) ratio. Pixels whose polynomial does not
invert are skipped."""

import csv
import sys
import numpy as np
from pathlib import Path
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/raw_injection")
from inject_uncal import _poly, invert_linearity, linearity_coeffs

W = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work")
head = fits.getheader(W / "orig/uncal/jw01274002001_04103_00001-seg009_nrcalong_uncal.fits")
lin, _ = linearity_coeffs(
    Path("/scratch/imalsky/crds_cache/references/jwst/nircam/jwst_nircam_linearity_0052.fits"), head
)
rate = np.nanmedian(np.load(W / "orig/dump/09_ramp_fit_sci.npy"), axis=0)  # [ny, nx] DN/s (rate above bias, incl. bg)
with (W / "inj/uncal/jw01274002001_04103_00001-seg009_nrcalong_uncal_injected_columns.csv").open() as fh:
    rows = list(csv.DictReader(fh))
col = np.array([int(r["column"]) for r in rows])
tr = np.array([int(r["trace_row"]) for r in rows])
yy = (tr[:, None] + np.arange(-9, 10)[None, :]).ravel()
xx = np.repeat(col, 19)
F = rate[yy, xx]
co = lin[:, yy, xx]
keep = np.isfinite(F) & (F > 0)
F, co = F[keep], co[:, keep]
TF = 0.34061
t = TF * np.arange(1, 9)
tg = TF * (2 * np.arange(4) + 1.5)


def cds(Fr):
    q = Fr[None, None, :] * t[:, None][None]  # [1, 8, n]
    raw, ok = invert_linearity(co[:, None, None, :], q, q.copy())
    grp = raw[0].reshape(4, 2, -1).mean(axis=1)
    L = _poly(co[:, None, :], grp)[0]
    return (L[-1] - L[0]) / (tg[-1] - tg[0]), ok


a, ok1 = cds(F)
b, ok2 = cds(0.99 * F)
ok = ok1 & ok2
d = b[ok] - a[ok]
e = -0.01 * a[ok]
print(
    f"{ok.sum()} of {ok.size} aperture pixels; rate-weighted change ratio {d.sum() / e.sum():.7f}; "
    f"brightest pixel {F.max():.0f} DN/s, fluence at the last read {F.max() * t[-1]:.0f} DN; "
    f"per-pixel ratio 1st-99th percentile {np.percentile(d / e, 1):.6f} to {np.percentile(d / e, 99):.6f}"
)
