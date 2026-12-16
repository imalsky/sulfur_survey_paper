"""Compare our GJ 341 b Stage 4 light curves with the light curves the record published after its Stage 5.

usage: compare_f444w_lc.py OURS_LCDATA.h5 PUBLISHED_S6_LC.h5 CLIP

The record publishes no Stage 4 file. Its light-curve file holds the flux after Stage 5's normalisation and its
first CLIP integrations removed (manual_clip of its Stage 5 control file), with time minus 60000 and no mask.
Per channel this prints how nearly the published flux is a constant times ours on the points ours keeps, and the
same for the error. A constant ratio of 1 / mean(ours) is the normalisation by the mean flux of the kept points.
"""

import sys

import h5py
import numpy as np
import xarray as xr


def main() -> None:
    """Print the comparison named on the command line."""
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    clip = int(sys.argv[3])
    with h5py.File(sys.argv[1]) as a, xr.open_dataset(sys.argv[2], engine="h5netcdf") as p:
        t_ours, flux, err, mask = (a[k][()][..., clip:] for k in ("time", "data", "err", "mask"))
        pub_flux, pub_err = p["lcdata"].values, p["lcerr"].values
        sys.stdout.write(f"shape ours {flux.shape}, published {pub_flux.shape}\n")
        if flux.shape != pub_flux.shape:
            raise SystemExit("the two files do not hold the same channels and integrations")
        dt = np.max(np.abs(t_ours - 60000 - p["time"].values))
        sys.stdout.write(f"time: largest |ours - 60000 - published| {dt:.3e}\n")
        good = np.logical_not(mask.astype(bool)) & np.isfinite(flux) & np.isfinite(pub_flux)
        sys.stdout.write(f"points ours keeps {int(good.sum())} of {good.size}; ours masks {int(mask.sum())}\n")
        spread, norm, err_spread = [], [], []
        for c in range(flux.shape[0]):
            g = good[c]
            ratio = pub_flux[c, g] / flux[c, g]
            spread.append(np.std(ratio) / np.mean(ratio))
            norm.append(np.mean(ratio) * np.mean(flux[c, g]) - 1)
            err_ratio = pub_err[c, g] / err[c, g]
            err_spread.append(np.std(err_ratio) / np.mean(err_ratio))
        sys.stdout.write(f"flux: published / ours spread per channel, largest {np.max(spread):.2e}\n")
        sys.stdout.write(f"flux: mean(ratio) * mean(ours) - 1, largest |.| {np.max(np.abs(norm)):.2e}\n")
        sys.stdout.write(f"error: published / ours spread per channel, largest {np.max(err_spread):.2e}\n")


if __name__ == "__main__":
    main()
