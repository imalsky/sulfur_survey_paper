"""Fraction of pixels flagged JUMP_DET in the Stage 1 files of WASP-15b, per file and per range of integrations.

usage: jump_flags.py STAGE1_DIR [STAGE1_DIR ...]
The published files cut the visit at integrations 260 and 520; the archive files cut it at 230 and 460. So the
ranges are counted over the whole visit: 0-519, and 520-684 (the baseline after the transit).
"""

import pathlib
import sys

import numpy as np
from astropy.io import fits

JUMP_DET = 4
RANGES = ((0, 520), (520, 685))
for folder in sys.argv[1:]:
    per_integration = []
    for f in sorted(pathlib.Path(folder).glob("*rateints.fits")):
        with fits.open(f) as hdul:
            dq, head = hdul["DQ"].data, hdul[0].header
            flagged = (dq & JUMP_DET) > 0
            per_integration.append(flagged.mean(axis=(1, 2)))
            print(
                f"{f.name}: {dq.shape[0]} integrations, S_JUMP {head.get('S_JUMP')}, "
                f"jwst {head.get('CAL_VER')}, {head.get('CRDS_CTX')};"
                f" pixels flagged JUMP_DET {flagged.mean():.5f}; "
                f"integrations with any flag {int(flagged.any(axis=(1, 2)).sum())}"
            )
    visit = np.concatenate(per_integration)
    print(
        f"{folder}: {visit.size} integrations; " + "; ".join(f"{a}-{b - 1}: {visit[a:b].mean():.5f}" for a, b in RANGES)
    )
