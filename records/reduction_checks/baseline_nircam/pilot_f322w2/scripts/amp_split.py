"""Split a depth difference between two lsq_depths.py labels by detector amplifier.

usage: amp_split.py PILOT_DIR LSQ_CSV LABEL_A LABEL_B [LABEL_A LABEL_B ...]
PILOT_DIR is the pilot work folder (it holds record/, the record's Zenodo files).
Each bin is placed on the amplifier of its centre column (boundaries AMP_EDGES; the record's wavelength-column
table maps a bin centre to a column). Prints the rms of A - B, the mean per amplifier and the share of the mean
square carried by the amplifier means: near 1 says the difference is a per-amplifier offset (a Stage 1 common
mode), near 0 that it is column to column.
"""

import csv
import pathlib
import sys

import h5py
import numpy as np

RECORD_S3 = pathlib.Path("record") / "ZENODO" / "1_TIME_SERIES_SPECTRA" / "NIRCam_F322W2_Spectra.h5"  # in PILOT_DIR
AMP_EDGES = [512, 1024, 1536]  # detector columns
PPM = 1e6


def main() -> None:
    """Print one line per pair of labels."""
    if len(sys.argv) < 5 or len(sys.argv) % 2 == 0:
        raise SystemExit(__doc__)
    with h5py.File(pathlib.Path(sys.argv[1]) / RECORD_S3) as h:
        x, w = h["x"][()].astype(float), h["wave_1d"][()].astype(float)
    order = np.argsort(w)
    with pathlib.Path(sys.argv[2]).open() as f:
        rows = list(csv.DictReader(f))

    def get(label: str) -> tuple[np.ndarray, np.ndarray]:
        sel = [r for r in rows if r["label"] == label]
        return np.array([float(r["wave_mid"]) for r in sel]), np.array([float(r["depth"]) for r in sel])

    for a, b in zip(sys.argv[3::2], sys.argv[4::2], strict=True):
        wm, da = get(a)
        _, db = get(b)
        d = (da - db) * PPM
        amp = np.digitize(np.interp(wm, w[order], x[order]), AMP_EDGES)
        means = [d[amp == k].mean() for k in range(4)]
        between = sum(np.sum(amp == k) * means[k] ** 2 for k in range(4)) / d.size
        parts = ", ".join(f"A{k} {means[k]:+.1f} ({np.sum(amp == k)} bins)" for k in range(4))
        sys.stdout.write(
            f"{a} - {b}: rms {np.sqrt(np.mean(d**2)):.1f} ppm; mean per amplifier {parts}; "
            f"amplifier share of the mean square {between / np.mean(d**2):.2f}\n"
        )


if __name__ == "__main__":
    main()
