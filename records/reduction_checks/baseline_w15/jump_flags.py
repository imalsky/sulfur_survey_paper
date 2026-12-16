"""Fraction of pixels flagged JUMP_DET in each published WASP-15b Stage 1 file.

usage: jump_flags.py STAGE1_DIR [STAGE1_DIR ...]
"""
import pathlib
import sys

import numpy as np
from astropy.io import fits

JUMP_DET = 4
for folder in sys.argv[1:]:
    for f in sorted(pathlib.Path(folder).glob("*rateints.fits")):
        with fits.open(f) as hdul:
            dq, head = hdul["DQ"].data, hdul[0].header
            flagged = (dq & JUMP_DET) > 0
            print(f"{f.name}: {dq.shape[0]} integrations, S_JUMP {head.get('S_JUMP')}, jwst {head.get('CAL_VER')}, {head.get('CRDS_CTX')};"
                  f" pixels flagged JUMP_DET {flagged.mean():.5f}; integrations with any flag {int(flagged.any(axis=(1, 2)).sum())}")
