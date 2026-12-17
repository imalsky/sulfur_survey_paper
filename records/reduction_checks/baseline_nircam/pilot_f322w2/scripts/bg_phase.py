"""What the group-level background removed in the aperture, before and in transit, per amplifier.

usage: bg_phase.py BASE_STAGE1_DIR ARM_STAGE1_DIR
For each integration, the median over the aperture rows (TRACE_ROW +-SPEC_HW) of BASE - ARM rateints (DN/s) in
each amplifier's columns, and the same relative to the BASE aperture flux. A removed level that drops in transit
in proportion to the stellar flux says the background estimate holds starlight; a constant one does not change
depths. Prints the out-of-transit level and its in-transit change per amplifier.
"""

import pathlib
import sys

import numpy as np
from astropy.io import fits

TRACE_ROW, SPEC_HW = 35, 9  # rateints rows of the aperture (brightest row 35, jump_flags.py)
AMPS = [(4, 512), (512, 1024), (1024, 1536), (1536, 1724)]  # record columns in each amplifier
T1, T4 = 59782.9417, 59783.0613  # contacts, BMJD_TDB (Carter et al. 2024 Table 1 orbit)
CORE = 0.6


def say(text: str) -> None:
    """Print one line."""
    sys.stdout.write(text + "\n")


def main() -> None:
    """Print the removed level per amplifier and phase."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    rows = slice(TRACE_ROW - SPEC_HW, TRACE_ROW + SPEC_HW + 1)
    removed, flux, times = [], [], []
    for fb in sorted(pathlib.Path(sys.argv[1]).glob("*rateints.fits")):
        fa = pathlib.Path(sys.argv[2]) / fb.name
        with fits.open(fb) as hb, fits.open(fa) as ha:
            b, a = hb["SCI"].data[:, rows], ha["SCI"].data[:, rows]
            times.append(hb["INT_TIMES"].data["int_mid_BJD_TDB"])
        removed.append(np.stack([np.nanmedian((b - a)[:, :, x0:x1], axis=(1, 2)) for x0, x1 in AMPS], axis=1))
        flux.append(np.stack([np.nansum(b[:, :, x0:x1], axis=(1, 2)) / (x1 - x0) for x0, x1 in AMPS], axis=1))
    t, rem, fl = np.concatenate(times), np.concatenate(removed), np.concatenate(flux)
    mid, half = 0.5 * (T1 + T4), 0.5 * (T4 - T1) * CORE
    inn, out = np.abs(t - mid) < half, (t < T1 - 0.01) | (t > T4 + 0.01)
    for k, (x0, x1) in enumerate(AMPS):
        lvl_out, lvl_in = np.median(rem[out, k]), np.median(rem[inn, k])
        f_out = np.median(fl[out, k])
        say(
            f"columns {x0}-{x1 - 1}: removed per pixel out of transit {lvl_out:+.4f} DN/s, in-transit change "
            f"{lvl_in - lvl_out:+.4f} DN/s; summed over the {rows.stop - rows.start} aperture rows that is "
            f"{(lvl_in - lvl_out) * (rows.stop - rows.start) / f_out * 1e6:+.1f} ppm of the column flux; "
            f"scatter of the removed level {np.std(rem[out, k]):.4f} DN/s"
        )


if __name__ == "__main__":
    main()
