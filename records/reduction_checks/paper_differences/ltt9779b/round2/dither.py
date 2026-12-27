"""Raw NRS2 files with an independent -1/0/+1 DN added to every readout (chances 1/4, 1/2, 1/4; 0.71 DN rms, 7 % of the read noise). dither.py SEED OUT_DIR"""
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

seed, out = int(sys.argv[1]), Path(sys.argv[2])
out.mkdir(exist_ok=True)
rng = np.random.default_rng(seed)
for f in sorted(Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/uncal").glob("*_nrs2_uncal.fits")):
    with fits.open(f) as h:
        d = h["SCI"].data
        for i in range(len(d)):
            step = rng.integers(0, 2, d[i].shape) + rng.integers(0, 2, d[i].shape) - 1
            d[i] = np.clip(d[i].astype(np.int32) + step, 0, 65535).astype(np.uint16)
        h["SCI"].data = d
        h.writeto(out / f.name, overwrite=True)
print("dithered", seed, flush=True)
