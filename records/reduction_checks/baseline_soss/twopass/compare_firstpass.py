"""Compare our first-pass products with the record's Reduction/first_run files.

usage: python -I compare_firstpass.py STAGE1_DIR STAGE2_DIR PRODUCTS_DIR RECORD_FIRST_RUN [--flags-csv OUT.csv]

- Pixel flags: our *pixelflags.fits (Stage 1) against the record's, both joined in time (ours are cut 86/84/84, the
  record's 94/94/66): flagged pixels per integration on each side and on one side only.
- Centroids: our TracingStep *_centroids.csv (Stage 2) against the record's, column by column (largest and median
  absolute difference in pixels, over finite values).
- Smoothed light curve *_lcestimate.npy (Stage 2) and the notebook products in PRODUCTS_DIR (white_lcurve_order1.npy,
  spectral_lightcurve_order{1,2}.npy): largest and median absolute difference in ppm.
The record's files are only read (FITS, CSV, .npy without pickles); run with -I.
"""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

PPM = 1e6


def flags(folder: Path) -> np.ndarray:
    """Return the binary flags of the three *-seg00N_*pixelflags.fits files of folder, joined in time."""
    files = sorted(folder.glob("*-seg00?_*pixelflags.fits"))
    if len(files) != 3:
        raise SystemExit(f"expected 3 pixel-flag files in {folder}, found {[f.name for f in files]}")
    return np.concatenate([np.asarray(fits.getdata(f, 1)) != 0 for f in files])


def one(folder: Path, pattern: str) -> Path:
    """Return the single file of folder matching pattern."""
    found = sorted(folder.glob(pattern))
    if len(found) != 1:
        raise SystemExit(f"expected one {pattern} in {folder}, found {found}")
    return found[0]


def read_csv(path: Path) -> dict[str, np.ndarray]:
    """Return the numeric columns of a centroids CSV.

    Lines starting with # are comments; an empty field, written where an order has no trace, becomes NaN.
    """
    with path.open() as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    return {k: np.array([float(r[k]) if r[k] != "" else np.nan for r in rows]) for k in rows[0]}


def ppm(ours: np.ndarray, ref: np.ndarray) -> str:
    """Return the largest and median absolute difference in ppm as text."""
    if ours.shape != ref.shape:
        raise SystemExit(f"shapes differ: ours {ours.shape}, record {ref.shape}")
    d = np.abs(ours - ref) * PPM
    nan = f"NaN ours {np.isnan(ours).sum()} record {np.isnan(ref).sum()}"
    return f"max {np.nanmax(d):.1f} ppm, median {np.nanmedian(d):.2f} ppm, {nan}"


def main() -> None:
    """Run every comparison and print one line each."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage1", type=Path)
    parser.add_argument("stage2", type=Path)
    parser.add_argument("products", type=Path)
    parser.add_argument("record", type=Path)
    parser.add_argument("--flags-csv", type=Path)
    args = parser.parse_args()
    out = []
    fo, fr = flags(args.stage1), flags(args.record)
    if fo.shape != fr.shape:
        raise SystemExit(f"flag cubes differ in shape: ours {fo.shape}, record {fr.shape}")
    n_o, n_r = fo.sum(axis=(1, 2)), fr.sum(axis=(1, 2))
    only_o = (fo & np.logical_not(fr)).sum(axis=(1, 2))
    only_r = (fr & np.logical_not(fo)).sum(axis=(1, 2))
    out.append(f"pixel flags: total ours {n_o.sum()}, record {n_r.sum()}, ours only {only_o.sum()}, record only "
               f"{only_r.sum()} of {fo.size}; per integration medians: ours {np.median(n_o):.0f}, "
               f"record {np.median(n_r):.0f}, ours only {np.median(only_o):.0f}, "
               f"record only {np.median(only_r):.0f}")  # fmt: skip
    if args.flags_csv is not None:
        with args.flags_csv.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["integration", "flagged_ours", "flagged_record", "ours_only", "record_only"])
            w.writerows(zip(range(len(n_o)), n_o, n_r, only_o, only_r, strict=True))
    co = read_csv(one(args.stage2, "*_centroids.csv"))
    cr = read_csv(one(args.record, "*_centroids.csv"))
    if set(co) != set(cr):
        raise SystemExit(f"centroid columns differ: ours {sorted(co)}, record {sorted(cr)}")
    for k in sorted(co):
        ok = np.isfinite(co[k]) & np.isfinite(cr[k])
        d = np.abs(co[k][ok] - cr[k][ok])
        out.append(f"centroids {k}: {ok.sum()} of {co[k].size} finite on both sides; abs diff max {d.max():.4g}, "
                   f"median {np.median(d):.4g} pixels")  # fmt: skip
    lo, lr = np.load(one(args.stage2, "*_lcestimate.npy")), np.load(one(args.record, "*_lcestimate.npy"))
    out.append(f"lcestimate: {ppm(lo, lr)}")
    names = ("white_lcurve_order1.npy", "spectral_lightcurve_order1.npy", "spectral_lightcurve_order2.npy")
    out += [f"{n}: {ppm(np.load(args.products / n), np.load(args.record / n))}" for n in names]
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
