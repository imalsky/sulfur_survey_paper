"""Compare our Stage 2 calints of one segment with the record's (jwst 1.8.3, jwst_1045), array by array.

usage: compare_calints.py OURS_CALINTS RECORD_CALINTS

Prints, for SCI, ERR, DQ, WAVELENGTH and the variances, inside the Stage 3 window of the record (rows 140-392,
columns 11-59) and on the whole frame: the fraction of points that agree to 1e-6 and 1e-3, the median and largest
relative difference, and where the differences sit (by detector row, column and integration). Also the header
keys that name the reference files and step status.
"""

import sys

import numpy as np
from astropy.io import fits

ROWS = slice(140, 393)  # the record's ywindow (detector rows, the dispersion axis)
COLS = slice(11, 60)  # the record's xwindow (detector columns)
TRACE_COLS = slice(31, 42)  # trace core: the record's aperture, spec_hw 5 about column 36
DO_NOT_USE = 1
HEADER_KEYS = ("CAL_VER", "CRDS_CTX", "R_GAIN", "R_DARK", "R_FLAT", "R_LINEAR", "R_MASK", "R_RESET", "R_SPCWCS")
HEADER_KEYS += ("R_READNO", "R_SATURA", "S_JUMP", "S_RESET", "S_FRSTFR", "S_LASTFR", "S_DARK", "S_FLAT", "S_REFPIX")


def say(message: str) -> None:
    """Print one line."""
    print(message, flush=True)  # noqa: T201


def rel_stats(name: str, ours: np.ndarray, rec: np.ndarray, region: str) -> np.ndarray:
    """Print agreement statistics of two arrays; return the relative difference (NaN where either is not finite)."""
    ok = np.isfinite(ours) & np.isfinite(rec) & (rec != 0)
    rel = np.full(ours.shape, np.nan)
    rel[ok] = (ours[ok] - rec[ok]) / np.abs(rec[ok])
    a = np.abs(rel[ok])
    say(
        f"  {name:12s} {region:7s} n={ok.sum():9d}  |d|<1e-6 {np.mean(a < 1e-6):.4f}  |d|<1e-3 {np.mean(a < 1e-3):.4f}"
        f"  median d {np.median(rel[ok]):+.3e}  median |d| {np.median(a):.3e}  max |d| {a.max():.3e}"
    )
    return rel


def main() -> None:
    """Compare the two files named on the command line."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    with fits.open(sys.argv[1]) as a, fits.open(sys.argv[2]) as b:
        for key in HEADER_KEYS:
            va, vb = a[0].header.get(key, "-"), b[0].header.get(key, "-")
            say(f"header {key:9s} ours {str(va)[:48]:48s} record {str(vb)[:48]}")
        ta, tb = a["INT_TIMES"].data["int_mid_BJD_TDB"], b["INT_TIMES"].data["int_mid_BJD_TDB"]
        na, nb = a["INT_TIMES"].data["integration_number"], b["INT_TIMES"].data["integration_number"]
        common, ia, ib = np.intersect1d(na, nb, return_indices=True)
        say(
            f"integrations ours {na[0]}-{na[-1]} ({na.size}), record {nb[0]}-{nb[-1]} ({nb.size}); compared: the "
            f"{common.size} both hold; largest time difference {np.abs(ta[ia] - tb[ib]).max() * 86400:.3e} s"
        )
        for ext in ("SCI", "ERR", "VAR_POISSON", "VAR_RNOISE", "VAR_FLAT"):
            say(f"{ext} (units ours {a[ext].header.get('BUNIT')}, record {b[ext].header.get('BUNIT')})")
            ours, rec = a[ext].data[ia].astype(float), b[ext].data[ib].astype(float)
            rel = rel_stats(ext, ours, rec, "frame")
            win = rel_stats(ext, ours[:, ROWS, COLS], rec[:, ROWS, COLS], "window")
            rel_stats(ext, ours[:, ROWS, TRACE_COLS], rec[:, ROWS, TRACE_COLS], "trace")
            if ext == "SCI":
                med_row = np.nanmedian(win, axis=(0, 2))
                med_col = np.nanmedian(win, axis=(0, 1))
                med_int = np.nanmedian(win, axis=(1, 2))
                say(f"  SCI window, median d by row (every 25th from 140): {np.round(med_row[::25], 4).tolist()}")
                say(f"  SCI window, median d by column 11-59: {np.round(med_col, 4).tolist()}")
                say(
                    f"  SCI window, median d by integration: first {med_int[0]:+.4f}, last {med_int[-1]:+.4f}, "
                    f"spread (16-84 %) {np.nanpercentile(med_int, 16):+.4f} to {np.nanpercentile(med_int, 84):+.4f}"
                )
                del rel
        da, db = a["DQ"].data[ia], b["DQ"].data[ib]
        for region, sl in (("frame", np.s_[:, :, :]), ("window", np.s_[:, ROWS, COLS])):
            na, nb = (da[sl] & DO_NOT_USE) > 0, (db[sl] & DO_NOT_USE) > 0
            say(
                f"DQ DO_NOT_USE {region}: ours {na.mean():.5f}, record {nb.mean():.5f}, same flag "
                f"{np.mean(na == nb):.5f}; ours only {np.mean(na & ~nb):.5f}, record only {np.mean(nb & ~na):.5f}"
            )
        for bit, name in ((2, "SATURATED"), (4, "JUMP_DET")):
            fa, fb = (da[:, ROWS, COLS] & bit) > 0, (db[:, ROWS, COLS] & bit) > 0
            say(f"DQ {name} window: ours {fa.mean():.5f}, record {fb.mean():.5f}")
        wa, wb = a["WAVELENGTH"].data.astype(float), b["WAVELENGTH"].data.astype(float)
        dw = wa[ROWS, 36] - wb[ROWS, 36]
        say(
            f"WAVELENGTH column 36, rows 140-392: ours minus record median {np.nanmedian(dw):+.4f} um, range "
            f"{np.nanmin(dw):+.4f} to {np.nanmax(dw):+.4f} um; at rows 140/244/392 ours "
            f"{wa[140, 36]:.4f}/{wa[244, 36]:.4f}/{wa[392, 36]:.4f}, record {wb[140, 36]:.4f}/{wb[244, 36]:.4f}/"
            f"{wb[392, 36]:.4f}"
        )


if __name__ == "__main__":
    main()
