"""Per group: the tool linearized change in its own frame and in jwst frame, against its target; every STEP-th entry (argv 1)."""

import sys

STEP = int(sys.argv[1])
import numpy as np
from astropy.io import fits

src = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/analyze.py").read()
sys.argv = [sys.argv[0], "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work", "inj"]
exec(src.split('print("pixels without')[0])
from inject_uncal import _poly, _subarray_cut, linearity_coeffs

C = "/scratch/imalsky/crds_cache/references/jwst/nircam/"
lin, _ = linearity_coeffs(Path(C + "jwst_nircam_linearity_0052.fits"), head)
sb = _subarray_cut(Path(C + "jwst_nircam_superbias_0211.fits"), "SCI", head)
sb[np.logical_not(np.isfinite(sb))] = 0.0
ro = fits.getdata(W / "orig/uncal" / f"{SEG}.fits", "SCI")[use].astype(np.float64)
ri = fits.getdata(W / "inj/uncal" / f"{SEG}.fits", "SCI")[use].astype(np.float64)
Lo = np.asarray(np.load(W / "orig/dump/06_linearity_sci.npy", mmap_mode="r")[use])
Li = np.asarray(np.load(W / "inj/dump/06_linearity_sci.npy", mmap_mode="r")[use])
Jo = np.asarray(np.load(W / "orig/dump/08_jump_sci.npy", mmap_mode="r")[use])
Bc = 0.0
tgt = np.zeros(4)
real_tool = np.zeros(4)
real_jwst = np.zeros(4)
dl = []
for j in range(0, col.size, STEP):
    c = col[j]
    k = np.flatnonzero(inj[j])
    good = GOOD[:, k, c][:, None, :]
    co = lin[:, :, c][:, None, None, :]
    p = ro[:, :, :, c] - sb[:, c]
    off = np.median(p[:, :, ref[j]], axis=2)[:, :, None]
    p -= off
    l = _poly(co, p)[0]
    level = np.median(l[:, :, ref[j]], axis=2)[:, :, None]
    t = (fu[:, j] - 1)[:, None, None] * (l[:, :, k] - level)
    pn = ri[:, :, k, c] - sb[k, c] - off
    realt = _poly(co[..., k], pn)[0] - l[:, :, k]
    realj = Li[:, :, k, c].astype(np.float64) - Lo[:, :, k, c]
    tgt += np.sum(np.where(good, t, 0), axis=(0, 2))
    real_tool += np.sum(np.where(good, realt, 0), axis=(0, 2))
    real_jwst += np.sum(np.where(good, realj, 0), axis=(0, 2))
    x = Lo[:, :, k, c]  # jwst linearized; compare its argument offset with the tool's via the linear term
    jo = Jo[:, :, :, c].astype(np.float64)
    rc = np.where(GOOD[:, :, c], (jo[:, -1] - jo[:, 0]), np.nan)
    Bc += np.sum(
        np.where(GOOD[:, k, c], (fu[:, j] - 1)[:, None] * (rc[:, k] - np.nanmedian(rc[:, ref[j]], axis=1)[:, None]), 0)
    )
    dl.append(np.median(Lo[:, :, ref[j], c], axis=(0, 2)) - np.median(l[:, :, ref[j]], axis=(0, 2)))
print("per group realized/target, tool frame:", " ".join(f"{v:.6f}" for v in real_tool / tgt))
print("per group realized/target, jwst frame:", " ".join(f"{v:.6f}" for v in real_jwst / tgt))
print(
    "CDS realized/target: tool frame %.6f jwst frame %.6f"
    % ((real_tool[3] - real_tool[0]) / (tgt[3] - tgt[0]), (real_jwst[3] - real_jwst[0]) / (tgt[3] - tgt[0]))
)
print("median off-trace level, jwst minus tool frame, by group (DN):", np.round(np.median(dl, axis=0), 2))
print(
    "tool target (CDS, its own frame, before dark) over the compare-style intent (CDS of dark-subtracted ramps above the rate-image off-trace median): %.6f"
    % ((tgt[3] - tgt[0]) / Bc)
)
