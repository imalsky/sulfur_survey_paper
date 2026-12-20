"""Jump flags in the aperture per integration, from a Stage 1 run's rateints files (NRS1).

usage: jumpflags.py STAGE1_RUN_DIR OUT_CSV
For each integration: the number of aperture pixels (trace row +-4, columns 600-2039) flagged JUMP_DET (4) or
DO_NOT_USE (1), and the fraction of the aperture flux they carry (from the median frame). Prints the in-transit
(integrations 65-140) and out-of-transit means.
"""

import glob
import sys

import numpy as np
import pandas as pd
from astropy.io import fits

JUMP, DNU = 4, 1
X0, X1, HW = 600, 2040, 4
IN0, IN1 = 65, 141


def main():
    files = sorted(glob.glob(f"{sys.argv[1]}/*rateints.fits"))
    sci = np.concatenate([fits.getdata(f, "SCI") for f in files])
    dq = np.concatenate([fits.getdata(f, "DQ") for f in files])
    med = np.nanmedian(sci, axis=0)
    trace = np.argmax(np.nan_to_num(med[:, X0:X1]), axis=0)
    rows = np.arange(med.shape[0])[:, None]
    ap = np.zeros(med.shape, bool)
    ap[:, X0:X1] = np.abs(rows - trace[None, :]) <= HW
    w = np.where(ap, np.nan_to_num(med), 0.0)
    out = []
    for i in range(sci.shape[0]):
        j, d = (dq[i] & JUMP) > 0, (dq[i] & DNU) > 0
        out.append(
            dict(
                i=i,
                n_jump=int((j & ap).sum()),
                n_dnu=int((d & ap).sum()),
                fluxfrac_jump=float(w[j].sum() / w.sum()),
                fluxfrac_dnu=float(w[d].sum() / w.sum()),
            )
        )
    df = pd.DataFrame(out)
    df.to_csv(sys.argv[2], index=False)
    tin = (df.i >= IN0) & (df.i < IN1)
    for c in ("n_jump", "n_dnu", "fluxfrac_jump", "fluxfrac_dnu"):
        print(f"{c:14s} in {df[c][tin].mean():.4g}  out {df[c][~tin].mean():.4g}")


if __name__ == "__main__":
    main()
