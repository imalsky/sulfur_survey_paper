"""Per-column transit depths of two Stage 3 spectra, and the columns where they disagree.

usage: column_depths.py OURS_SPECDATA_H5 RECORD_H5 [CALINTS_FITS]
A column's depth is 1 - (mean in-transit flux over a line fitted to the baseline), using the central 60 % of the
transit and the baseline more than OUT_MARGIN_D outside the contacts. A column is listed when the two depths differ
by more than N_SIGMA robust standard deviations of all differences; for it, each reduction's depth is compared with
the median of its own neighbours (+-NEIGHBOURS columns), so the deviating reduction is named. With CALINTS_FITS,
the DQ flags set in every integration of that file on the aperture pixels of a listed column (rows
TRACE_ROW +-9) are printed: the static flags.
"""

import sys

import h5py
import numpy as np
from astropy.io import fits

T1, T4 = 59782.9417, 59783.0613  # first and last contact, BMJD_TDB: Carter et al. 2024 Table 1 orbit, T14 0.1196 d
CORE = 0.6  # fraction of the transit duration used as "in transit"
OUT_MARGIN_D = 0.01
N_SIGMA = 5.0
NEIGHBOURS = 5
TRACE_ROW, SPEC_HW = 34, 9  # calints rows of the aperture (record y axis; trace on row 34)
PPM = 1e6


def depths(time: np.ndarray, flux: np.ndarray) -> np.ndarray:
    """Return the per-column depth of a (time, column) flux array."""
    mid, half = 0.5 * (T1 + T4), 0.5 * (T4 - T1) * CORE
    inn = np.abs(time - mid) < half
    out = (time < T1 - OUT_MARGIN_D) | (time > T4 + OUT_MARGIN_D)
    out_d = []
    for col in flux.T.astype(float):
        ok = out & np.isfinite(col)
        base = np.polyval(np.polyfit(time[ok], col[ok], 1), time)
        out_d.append(1 - np.nanmean((col / base)[inn]))
    return np.array(out_d)


def local(d: np.ndarray, i: int) -> float:
    """Median depth of the neighbours of column index i, itself excluded."""
    idx = [j for j in range(i - NEIGHBOURS, i + NEIGHBOURS + 1) if j != i and 0 <= j < d.size]
    return float(np.median(d[idx]))


def main() -> None:
    """Print the outlier columns."""
    if len(sys.argv) not in (3, 4):
        raise SystemExit(__doc__)
    with h5py.File(sys.argv[1]) as a, h5py.File(sys.argv[2]) as b:
        t, x, w = b["time"][()], b["x"][()], b["wave_1d"][()]
        da, db = depths(t, a["optspec"][()]), depths(t, b["optspec"][()])
    dq = None
    if len(sys.argv) == 4:
        with fits.open(sys.argv[3]) as h:
            dq = np.bitwise_and.reduce(h["DQ"].data[:, TRACE_ROW - SPEC_HW : TRACE_ROW + SPEC_HW + 1], axis=0)
    diff = da - db
    sig = 1.4826 * np.median(np.abs(diff - np.median(diff)))
    sys.stdout.write(
        f"per-column depth, ours - record: median {np.median(diff) * PPM:+.0f} ppm, robust std "
        f"{sig * PPM:.0f} ppm; listed beyond {N_SIGMA:g} of it\n"
    )
    for i in np.where(np.abs(diff - np.median(diff)) > N_SIGMA * sig)[0]:
        ra, rb = da[i] - local(da, i), db[i] - local(db, i)
        who = "record" if abs(rb) > abs(ra) else "ours"
        flags = ""
        if dq is not None:
            col = dq[:, x[i]]
            flags = " DQ " + ",".join(f"r{TRACE_ROW - SPEC_HW + k}:{int(v)}" for k, v in enumerate(col) if v)
        sys.stdout.write(
            f"  x {x[i]} ({w[i]:.4f} um): ours {da[i] * PPM:.0f}, record {db[i] * PPM:.0f}; off its neighbours: "
            f"ours {ra * PPM:+.0f}, record {rb * PPM:+.0f} -> {who}{flags}\n"
        )


if __name__ == "__main__":
    main()
