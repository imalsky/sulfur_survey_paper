"""Fraction of pixels flagged JUMP_DET in the Stage 1 files of the F322W2 pilot, per segment, on and off the trace.

usage: jump_flags.py STAGE1_DIR [STAGE1_DIR ...]
As records/reduction_checks/baseline_w15/jump_flags.py, split by region: "trace" is the extraction aperture (the
brightest row of the median image, +-SPEC_HW rows, over the record's columns), "off" every pixel more than BG_HW rows
from it (the background region) in the same columns. Also the fraction by phase (before, in, after the transit).
"""

import pathlib
import sys

import numpy as np
from astropy.io import fits

JUMP_DET = 4
SPEC_HW, BG_HW = 9, 14  # the record's Stage 3 aperture and background half-widths
X0, X1 = 4, 1724  # the record's columns
# first and last contact, BMJD_TDB: T0 and orbit of Carter et al. 2024 Table 1, rp/rs 0.146, T14 = 0.1196 d
T1, T4 = 59782.9417, 59783.0613


def say(text: str) -> None:
    """Print one line."""
    sys.stdout.write(text + "\n")


def main() -> None:
    """Count the flags in every folder named."""
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    for folder in sys.argv[1:]:
        files = sorted(pathlib.Path(folder).glob("*rateints.fits"))
        trace_frac, off_frac, times = [], [], []
        for f in files:
            with fits.open(f) as hdul:
                dq, sci, head = hdul["DQ"].data, hdul["SCI"].data, hdul[0].header
                times.append(hdul["INT_TIMES"].data["int_mid_BJD_TDB"])  # already BMJD
            row = int(np.nanargmax(np.nanmedian(sci[:, :, X0:X1], axis=(0, 2))))
            flagged = (dq[:, :, X0:X1] & JUMP_DET) > 0
            rows = np.arange(dq.shape[1])
            on = np.abs(rows - row) <= SPEC_HW
            off = np.abs(rows - row) > BG_HW
            trace_frac.append(flagged[:, on].mean(axis=(1, 2)))
            off_frac.append(flagged[:, off].mean(axis=(1, 2)))
            say(
                f"{f.name}: {dq.shape[0]} integrations, {head.get('NGROUPS')} groups, trace row {row}, "
                f"jwst {head.get('CAL_VER')}, {head.get('CRDS_CTX')}; JUMP_DET on trace {flagged[:, on].mean():.5f},"
                f" off trace {flagged[:, off].mean():.5f}, all {flagged.mean():.5f}"
            )
        t, tr, of = np.concatenate(times), np.concatenate(trace_frac), np.concatenate(off_frac)
        phases = {"before": t < T1, "in": (t >= T1) & (t <= T4), "after": t > T4}
        say(
            f"{folder}: {t.size} integrations; by phase, on/off trace: "
            + "; ".join(f"{k} {tr[m].mean():.5f}/{of[m].mean():.5f}" for k, m in phases.items())
        )


if __name__ == "__main__":
    main()
