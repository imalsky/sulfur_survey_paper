"""Does a setting step change the noise of the WASP-15b light curves?

usage: setting_steps_scatter.py STEPS_DIR TAG [TAG ...]
For each step and detector: the point-to-point scatter of every binned light curve (1.4826 x the median absolute
deviation of the first differences, over root 2), as a ratio to the base run's.
"""

import pathlib
import sys

import numpy as np
import xarray as xr

root, tags = pathlib.Path(sys.argv[1]), sys.argv[2:]
PPM = 1e6


def scatter(tag: str, det: str) -> tuple[np.ndarray, np.ndarray]:
    """Return the point-to-point scatter in ppm and the wavelength of each bin of one step and detector."""
    files = sorted((root / tag / det / "Stage4_both_R100").glob("S4_*/ap*/*LCData.h5"), key=lambda p: p.stat().st_mtime)
    with xr.open_dataset(files[-1], engine="h5netcdf") as ds:
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        wavelength = ds["wavelength"].to_numpy()
    step = np.diff(flux / np.nanmedian(flux, axis=1, keepdims=True), axis=1)
    mad = np.nanmedian(np.abs(step - np.nanmedian(step, axis=1, keepdims=True)), axis=1)
    return 1.4826 * mad / np.sqrt(2) * PPM, wavelength


print("step    det   median scatter base, step (ppm)   ratio step/base: median, smallest, largest (um)")
for tag in tags:
    for det in ("nrs1", "nrs2"):
        if not (root / tag / det / "Stage4_both_R100").exists():
            continue
        (base, wl), (step, _) = scatter("base", det), scatter(tag, det)
        ratio = step / base
        print(
            f"{tag:7s} {det}  {np.median(base):6.0f} {np.median(step):6.0f}                 {np.median(ratio):.4f}  "
            f"{ratio.min():.4f}  {ratio.max():.4f} ({wl[np.argmax(ratio)]:.3f})"
        )
