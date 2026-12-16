"""Compare two exoTEDRF SOSS Stage 3 box-spectra files (*_box_spectra_fullres.fits) point by point.

usage: python -I compare_stage3.py OURS REFERENCE [--csv OUT.csv] [--where WHERE.csv]

REFERENCE is normally the record's Reduction/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits.
Both files hold, in exoTEDRF 2.0.0's layout (stage3.py format_soss_spectra), the extensions Wave Low O1, Wave Up O1,
Flux O1, Flux Err O1, the same four for order 2, and Time. For each order and quantity (wave_low, wave_up, flux,
flux_err) and for time it reports: points, points not identical (NaN on both sides counts as identical), largest and
median fractional difference |ours - ref| / |ref| over points finite on both sides with ref != 0, NaN counts on each
side, points where only one side is NaN, and points where ref is 0 and ours is not. --where writes, per order, the
median and largest flux fractional difference of each integration and of each column, to show where they sit. The
files are only read (astropy FITS data, no pickles), so the record file may be passed directly; run with -I.
"""

import argparse
import csv
import logging
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

QUANTITIES = ("wave_low", "wave_up", "flux", "flux_err")
EXTNAMES = {"wave_low": "Wave Low O{}", "wave_up": "Wave Up O{}", "flux": "Flux O{}", "flux_err": "Flux Err O{}"}
FIELDS = ("quantity", "order", "points", "not_identical", "max_frac", "median_frac", "nan_ours", "nan_ref",
          "nan_one_side", "ref_zero_ours_not")  # fmt: skip

log = logging.getLogger("compare_stage3")


def read(path: Path) -> dict[str, np.ndarray]:
    """Return every array of a Stage 3 file keyed 'quantity_order' (e.g. flux_1) and 'time'."""
    out = {}
    with fits.open(path) as hdul:
        for order in (1, 2):
            for q in QUANTITIES:
                out[f"{q}_{order}"] = np.asarray(hdul[EXTNAMES[q].format(order)].data, dtype=float)
        out["time"] = np.asarray(hdul["Time"].data, dtype=float)
    return out


def compare(ours: np.ndarray, ref: np.ndarray) -> dict[str, float]:
    """Return the point-by-point statistics of two arrays of equal shape."""
    if ours.shape != ref.shape:
        raise SystemExit(f"shapes differ: ours {ours.shape}, reference {ref.shape}")
    nan_o, nan_r = np.isnan(ours), np.isnan(ref)
    identical = (ours == ref) | (nan_o & nan_r)
    ok = np.isfinite(ours) & np.isfinite(ref) & (ref != 0)
    frac = np.abs(ours[ok] - ref[ok]) / np.abs(ref[ok])
    return {
        "points": ours.size,
        "not_identical": int((~identical).sum()),
        "max_frac": float(frac.max()) if frac.size else float("nan"),
        "median_frac": float(np.median(frac)) if frac.size else float("nan"),
        "nan_ours": int(nan_o.sum()),
        "nan_ref": int(nan_r.sum()),
        "nan_one_side": int((nan_o ^ nan_r).sum()),
        "ref_zero_ours_not": int(((ref == 0) & (ours != 0) & ~nan_o).sum()),
    }


def where(a: dict[str, np.ndarray], b: dict[str, np.ndarray], path: Path) -> None:
    """Write per order the median and largest flux fractional difference along each integration and each column."""
    rows = []
    for order in (1, 2):
        x, y = a[f"flux_{order}"], b[f"flux_{order}"]
        with np.errstate(divide="ignore", invalid="ignore"):
            frac = np.where(np.isfinite(x) & np.isfinite(y) & (y != 0), np.abs(x - y) / np.abs(y), np.nan)
        for axis, name in ((1, "integration"), (0, "column")):
            med, mx = np.nanmedian(frac, axis=axis), np.nanmax(frac, axis=axis)
            rows += [{"order": order, "axis": name, "index": i, "median_frac": m, "max_frac": v}
                     for i, (m, v) in enumerate(zip(med, mx, strict=True))]  # fmt: skip
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    log.info("wrote %d rows to %s", len(rows), path)


def main() -> None:
    """Compare the two files and print, and optionally write, one row per order and quantity."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("ours", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--csv", type=Path, help="write the rows to this CSV file")
    parser.add_argument("--where", type=Path, help="write per-integration and per-column flux differences here")
    args = parser.parse_args()
    logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(message)s")
    a, b = read(args.ours), read(args.reference)
    rows = []
    for order in (1, 2):
        rows += [{"quantity": q, "order": order, **compare(a[f"{q}_{order}"], b[f"{q}_{order}"])} for q in QUANTITIES]
    rows.append({"quantity": "time", "order": 0, **compare(a["time"], b["time"])})
    log.info("ours      %s\nreference %s", args.ours, args.reference)
    log.info("%-9s %5s %8s %13s %10s %10s %8s %8s %12s %17s", *FIELDS)
    for r in rows:
        log.info("%-9s %5d %8d %13d %10.3g %10.3g %8d %8d %12d %17d", *(r[f] for f in FIELDS))
    if args.csv is not None:
        with args.csv.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS)
            w.writeheader()
            w.writerows(rows)
    if args.where is not None:
        where(a, b, args.where)


if __name__ == "__main__":
    main()
