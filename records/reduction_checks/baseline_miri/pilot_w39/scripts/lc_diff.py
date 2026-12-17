"""Difference two of our Stage 4 light-curve files channel by channel, to tell a light-curve change from a fit change.

usage: lc_diff.py LCDATA_A.h5 LCDATA_B.h5

Each channel's flux is divided by its own median over the points both keep (so a gain change drops out); prints
per channel the rms and largest normalised flux difference B - A in ppm, the rms in units of A's point error,
and the points masked by one side only. A step whose light curves differ by a few ppm but whose depths move by
hundreds of ppm moved through the fit, not through the data.
"""

import sys

import h5py
import numpy as np


def load(path: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return wavelengths, flux, error and mask (True = masked) of every channel."""
    with h5py.File(path, "r") as f:
        wave = f["wave_mid"][()]
        flux = f["data"][()]
        err = f["err"][()]
        mask = f["mask"][()].astype(bool) if "mask" in f else ~np.isfinite(flux)
    return wave, flux, err, mask | ~np.isfinite(flux)


def main() -> None:
    """Print the per-channel differences."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    wa, fa, ea, ma = load(sys.argv[1])
    wb, fb, _, mb = load(sys.argv[2])
    if fa.shape != fb.shape or not np.allclose(wa, wb):
        raise ValueError(f"the files differ in shape {fa.shape} vs {fb.shape} or in wavelengths")
    print(f"B - A: {sys.argv[2]} minus {sys.argv[1]}")  # noqa: T201
    for c in range(fa.shape[0]):
        both = ~ma[c] & ~mb[c]
        na = fa[c] / np.median(fa[c][both])
        nb = fb[c] / np.median(fb[c][both])
        d = (nb - na)[both]
        rel_err = (ea[c] / np.median(fa[c][both]))[both]
        print(  # noqa: T201
            f"{wa[c]:7.3f} um  rms {np.sqrt(np.mean(d**2)) * 1e6:8.1f} ppm  largest {np.max(np.abs(d)) * 1e6:8.1f} ppm"
            f"  rms/err {np.sqrt(np.mean((d / rel_err) ** 2)):.4f}  masked A only {int((ma[c] & ~mb[c]).sum())}"
            f"  B only {int((mb[c] & ~ma[c]).sum())}"
        )


if __name__ == "__main__":
    main()
