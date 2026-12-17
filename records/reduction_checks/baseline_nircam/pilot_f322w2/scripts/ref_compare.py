"""Test two inferred causes of the replica-record differences against the 2022 and current NIRCam reference files.

usage: ref_compare.py OURS_SPECDATA_H5 RECORD_H5 CALINTS_FITS
The reference files are read from $CRDS_PATH/references/jwst/nircam/.
The full Stage 1-2 run under the late-2022 context (jwst_0967-1030 give the same NIRCam files) fails in jwst 2.0.1,
which asks that context for a reference type it does not hold, so the two reference files a cause rests on are
compared directly:
1. Bad-pixel mask (OLD_MASK, NEW_MASK): per column, do the aperture pixels carry DO_NOT_USE in the new mask only?
   The test is not selected by the depth difference: every column is sorted by that flag, and the per-column depth
   difference (ours - record, column_depths.depths) of the two groups is compared.
2. Flat (OLD_FLAT, NEW_FLAT): the aperture-weighted mean flat of each column against the ratio ours/record of the
   absolute optimal spectra. Our Stage 2 divides by NEW_FLAT; if the record divided by OLD_FLAT, the flux ratio
   is OLD/NEW times the rest (gain, extraction).
"""

import os
import pathlib
import sys

import h5py
import numpy as np
from astropy.io import fits
from column_depths import depths

OLD_MASK, NEW_MASK = "jwst_nircam_mask_0063.fits", "jwst_nircam_mask_0076.fits"  # jwst_0990, 1535
OLD_FLAT, NEW_FLAT = "jwst_nircam_flat_0142.fits", "jwst_nircam_flat_0756.fits"
DO_NOT_USE = 1
TRACE_ROW, SPEC_HW = 34, 9  # calints rows of the aperture (as column_depths.py)
PPM = 1e6


def say(text: str) -> None:
    """Print one line."""
    sys.stdout.write(text + "\n")


def cut(path: pathlib.Path, ext: str, head: fits.Header) -> np.ndarray:
    """Return a reference array cut to the calints rows and columns."""
    y0, x0 = head["SUBSTRT2"] - 1 + head["SLTSTRT2"] - 1, head["SUBSTRT1"] - 1 + head["SLTSTRT1"] - 1
    with fits.open(path) as h:
        return h[ext].data[y0 : y0 + head["SLTSIZE2"], x0 : x0 + head["SLTSIZE1"]]


def main() -> None:
    """Print the two tests."""
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    if not os.environ.get("CRDS_PATH"):
        raise SystemExit("CRDS_PATH is not set: export it to the CRDS cache folder (the one holding references/)")
    ref = pathlib.Path(os.environ["CRDS_PATH"]) / "references" / "jwst" / "nircam"
    with h5py.File(sys.argv[1]) as a, h5py.File(sys.argv[2]) as b:
        t, x = b["time"][()], b["x"][()].astype(int)
        ours, rec = a["optspec"][()].astype(float), b["optspec"][()].astype(float)
        medflux = b["medflux"][()].astype(float)
    with fits.open(sys.argv[3]) as h:
        head = h[0].header.copy()
        head.update({k: h["SCI"].header[k] for k in ("SLTSTRT1", "SLTSTRT2", "SLTSIZE1", "SLTSIZE2")})
    rows = slice(TRACE_ROW - SPEC_HW, TRACE_ROW + SPEC_HW + 1)

    old_m, new_m = (cut(ref / p, "DQ", head)[rows][:, x] & DO_NOT_USE for p in (OLD_MASK, NEW_MASK))
    new_only = ((new_m > 0) & (old_m == 0)).any(axis=0)
    old_only = ((old_m > 0) & (new_m == 0)).any(axis=0)
    both = ((old_m > 0) & (new_m > 0)).any(axis=0)
    diff = (depths(t, ours) - depths(t, rec)) * PPM
    say(f"aperture rows {rows.start}-{rows.stop - 1}, {x.size} columns; DO_NOT_USE in the aperture:")
    say(f"  new mask only: {new_only.sum()} columns, old only: {old_only.sum()}, in both: {both.sum()}")
    groups = {"new-only flag": new_only, "old-only flag": old_only, "flag in both": both}
    groups["no flag in either"] = np.logical_not(new_only | old_only | both)
    for name, sel in groups.items():
        d = diff[sel]
        if d.size:
            mad = 1.4826 * np.median(np.abs(d - np.median(d)))
            say(
                f"  {name:18s}: {d.size:4d} columns; depth ours-record median {np.median(d):+6.0f} ppm, robust std "
                f"{mad:5.0f}, rms {np.sqrt(np.mean(d**2)):5.0f}, |d| > 500 ppm: {np.mean(np.abs(d) > 500):.3f}"
            )

    prof = medflux[rows.start - 4 : rows.stop - 4] if medflux.shape[0] == 60 else None  # record y starts at row 4
    flats = [cut(ref / p, "SCI", head)[rows][:, x] for p in (OLD_FLAT, NEW_FLAT)]
    w = np.clip(prof, 0, None) if prof is not None else np.ones_like(flats[0])
    f_old, f_new = ((f * w).sum(axis=0) / w.sum(axis=0) for f in flats)
    ratio = np.nanmedian(ours, axis=0) / np.nanmedian(rec, axis=0)
    pred = f_old / f_new
    say(f"old flat in the aperture: median {np.median(f_old):.4f}, 5-95 % {np.percentile(f_old, [5, 95]).round(4)}")
    say(f"new flat in the aperture: median {np.median(f_new):.4f}, 5-95 % {np.percentile(f_new, [5, 95]).round(4)}")
    say(f"flux ratio ours/record: median {np.median(ratio):.4f}, 5-95 % {np.percentile(ratio, [5, 95]).round(4)}")
    rest = ratio / pred
    say(
        f"ratio / (old flat / new flat): median {np.median(rest):.4f}, 5-95 % {np.percentile(rest, [5, 95]).round(4)};"
        f" correlation of ratio with old/new: {np.corrcoef(ratio, pred)[0, 1]:+.3f}"
    )
    for lo in range(0, x.size, 215):
        s = slice(lo, lo + 215)
        say(
            f"  x {x[s][0]:4d}-{x[s][-1]:4d}: ratio {np.median(ratio[s]):.4f}, old/new flat {np.median(pred[s]):.4f}, "
            f"rest {np.median(rest[s]):.4f}"
        )


if __name__ == "__main__":
    main()
