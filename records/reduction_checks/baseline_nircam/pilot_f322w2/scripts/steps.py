"""Change in depth per bin of each one-setting arm against its base, from lsq_depths.py tables.

usage: steps.py LSQ_CSV BASE_LABEL [LABEL ...]   (default: every label in the file other than BASE_LABEL)
Prints, for each label, depth(label) - depth(base) over the 49 bins: mean, rms and largest, in ppm and in units of
the record's bin error, and the bin of the largest change.
"""

import csv
import sys
from collections import defaultdict

import numpy as np

PPM = 1e6


def main() -> None:
    """Read the table and print one line per label."""
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    rows = defaultdict(list)
    with open(sys.argv[1]) as fh:  # noqa: PTH123 - a plain read of a small table
        for r in csv.DictReader(fh):
            rows[r["label"]].append(r)
    base = sys.argv[2]
    labels = sys.argv[3:] or [k for k in rows if k != base]
    b = np.array([float(r["depth"]) for r in rows[base]])
    err = np.array([float(r["record_err"]) for r in rows[base]])
    wave = np.array([float(r["wave_mid"]) for r in rows[base]])
    sys.stdout.write(
        f"{'label':16s} minus {base}: mean ppm  rms ppm  largest ppm (um)   mean/err  rms/err  largest/err\n"
    )
    for lab in labels:
        d = np.array([float(r["depth"]) for r in rows[lab]]) - b
        k = int(np.argmax(np.abs(d)))
        z = d / err
        sys.stdout.write(
            f"{lab:16s} {d.mean() * PPM:20.1f} {d.std() * PPM:8.1f} {d[k] * PPM:+9.1f} ({wave[k]:.3f}) "
            f"{z.mean():+9.3f} {z.std():8.3f} {z[k]:+11.3f}\n"
        )


if __name__ == "__main__":
    main()
