"""Wavelength check of the F322W2 pilot: the pipeline's wavelength array and the pixel registration of the spectra.

usage: wave_check.py CALINTS_FITS OURS_SPECDATA_H5 RECORD_H5
1. The WAVELENGTH extension that jwst 2.0.1 writes (calibration context of the run) along the trace row, minus
   Eureka!'s built-in F322W2 cubic (the record's wavelengths), in nm, by column.
2. The shift in pixels between our median stellar spectrum and the record's, by cross-correlation in blocks of
   columns (a parabola through the three highest lags), to tell a constant shift from one that changes along x.
"""

import sys

import h5py
import numpy as np
from astropy.io import fits

X0, X1 = 4, 1724  # the record's columns
TRACE_ROW = 34  # brightest row of the record's median frame (its y axis starts at 4; index 30)
BLOCK = 200  # columns per cross-correlation block
MAX_LAG = 5
NM = 1e3


def cubic(x: np.ndarray) -> np.ndarray:
    """Eureka! 1.4's built-in F322W2 wavelength relation (S3_data_reduction/nircam.py), um."""
    xp = (x - 1571) / 1000
    return 3.9269369110332657 + 0.9811653393151226 * xp + 0.001666535535484272 * xp**2 - 0.002874123523765872 * xp**3


def shift(a: np.ndarray, b: np.ndarray) -> float:
    """Return the shift of a against b in pixels (positive: a's features sit at larger x)."""
    a = (a - a.mean()) / a.std()
    b = (b - b.mean()) / b.std()
    lags = np.arange(-MAX_LAG, MAX_LAG + 1)
    cc = np.array([np.sum(a[MAX_LAG + k : a.size - MAX_LAG + k] * b[MAX_LAG : b.size - MAX_LAG]) for k in lags])
    i = int(np.argmax(cc))
    if i in (0, lags.size - 1):
        return float(lags[i])
    y0, y1, y2 = cc[i - 1 : i + 2]
    return float(lags[i] + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2))


def highpass(s: np.ndarray, width: int = 15) -> np.ndarray:
    """Remove the continuum with a running median."""
    pad = np.pad(s, width, mode="edge")
    med = np.array([np.median(pad[i : i + 2 * width + 1]) for i in range(s.size)])
    return s - med


def main() -> None:
    """Print both checks."""
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    with fits.open(sys.argv[1]) as h:
        wave2d = h["WAVELENGTH"].data
        say_head = h[0].header.get("CRDS_CTX"), h[0].header.get("CAL_VER")
    x = np.arange(X0, X1)
    pipe = wave2d[TRACE_ROW, X0:X1]
    d = (pipe - cubic(x)) * NM
    sys.stdout.write(f"calints {sys.argv[1].split('/')[-1]}: context {say_head[0]}, jwst {say_head[1]}\n")
    sys.stdout.write("pipeline wavelength minus the cubic at the trace row (nm), by column:\n")
    for c in (4, 100, 300, 500, 700, 900, 1100, 1300, 1500, 1700, 1723):
        sys.stdout.write(f"  x {c:4d}: cubic {cubic(np.array([c]))[0]:.4f} um, pipeline - cubic {d[c - X0]:+.2f} nm\n")
    rows = [TRACE_ROW - 9, TRACE_ROW, TRACE_ROW + 9]
    spread = np.nanmax(np.abs(wave2d[rows[0], X0:X1] - wave2d[rows[2], X0:X1])) * NM
    sys.stdout.write(f"  largest change across the aperture (rows {rows[0]}-{rows[2]}): {spread:.3f} nm\n")
    fit = np.polyfit(x, d, 1)
    sys.stdout.write(f"  straight-line fit: {fit[1]:+.2f} nm at x=0, {fit[0] * 1000:+.2f} nm per 1000 columns\n")
    with h5py.File(sys.argv[2]) as a, h5py.File(sys.argv[3]) as b:
        sa, sb = np.nanmedian(a["optspec"][()], axis=0), np.nanmedian(b["optspec"][()], axis=0)
        xa, xb = a["x"][()], b["x"][()]
    common, ia, ib = np.intersect1d(xa, xb, return_indices=True)
    ha, hb = highpass(sa[ia]), highpass(sb[ib])
    sys.stdout.write("pixel shift, our median spectrum against the record's (pixels), by block of columns:\n")
    for start in range(0, common.size - BLOCK + 1, BLOCK):
        s = shift(ha[start : start + BLOCK], hb[start : start + BLOCK])
        sys.stdout.write(f"  x {common[start]}-{common[start + BLOCK - 1]}: {s:+.3f}\n")


if __name__ == "__main__":
    main()
