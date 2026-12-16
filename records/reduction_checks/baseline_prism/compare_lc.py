"""Compare two Eureka! Stage 4 light-curve files of one visit, array by array.

usage: compare_lc.py OURS_LCDATA.h5 PUBLISHED_LCDATA.h5

Prints, for the spectroscopic and the white light curves: the largest difference of the bin edges, the points that
only one file masks, and the relative difference of flux and error on the points that both keep.
"""

import sys

import h5py
import numpy as np


def kept(mask: np.ndarray) -> np.ndarray:
    """Return True where a point is kept.

    Eureka! before 1.0 stores True for a good point and later versions store True for a masked one. Kept points
    are the large majority in a light-curve file, so the convention is read from the mean.
    """
    flag = mask.astype(bool)
    return flag if flag.mean() > 0.5 else np.logical_not(flag)


def report(name: str, ours: np.ndarray, pub: np.ndarray, both: np.ndarray) -> None:
    """Print the relative difference of one array on the points both files keep."""
    rel = (ours[both] - pub[both]) / pub[both]
    print(
        f"  {name}: median {np.median(rel):+.2e}, median |d| {np.median(np.abs(rel)):.2e}, "
        f"max |d| {np.max(np.abs(rel)):.2e}, identical {np.mean(ours[both] == pub[both]):.4f} of {int(both.sum())}"
    )


def main() -> None:
    """Compare the two files named on the command line."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    with h5py.File(sys.argv[1]) as a, h5py.File(sys.argv[2]) as b:
        print(f"shape ours {a['data'].shape}, published {b['data'].shape}")
        if a["data"].shape != b["data"].shape:
            raise SystemExit("the two files do not hold the same channels and integrations")
        for key in ("wave_low", "wave_hi", "time"):
            print(f"  {key}: largest difference {np.max(np.abs(a[key][()] - b[key][()])):.3e}")
        for flux, err, mask in (("data", "err", "mask"), ("flux_white", "err_white", "mask_white")):
            if flux not in a or flux not in b:
                print(f"{flux}: not in both files, not compared")
                continue
            ours_kept, pub_kept = kept(a[mask][()]), kept(b[mask][()])
            finite = np.isfinite(a[flux][()]) & np.isfinite(b[flux][()])
            both = ours_kept & pub_kept & finite
            print(
                f"{flux}: kept by ours only {int((ours_kept & ~pub_kept).sum())}, by published only "
                f"{int((pub_kept & ~ours_kept).sum())}, masked in published {int((~pub_kept).sum())} of {pub_kept.size}"
            )
            report(flux, a[flux][()], b[flux][()], both)
            report(err, a[err][()], b[err][()], both)


if __name__ == "__main__":
    main()
