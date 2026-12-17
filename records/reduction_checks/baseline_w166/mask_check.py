"""Ours minus published for WASP-166b (rung 6 of the offset ladder) in bins with and without a masked column.

usage: mask_check.py SAMPLER_CSV S4_ECF SPECDATA_H5
SAMPLER_CSV is offset_sampler.csv; S4_ECF is the driver's saved Stage 4 control file of the publication bins
(its mask_columns list); SPECDATA_H5 is the Stage 3 spectra file, for the wavelength of each column.
"""

import pathlib
import sys

import numpy as np
import pandas as pd
import xarray as xr

RED_EDGE_UM = 4.6


def main() -> None:
    """Print the mean difference of the red and blue bins, split by whether a bin holds a masked column."""
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    sampler_csv, s4_ecf, specdata = sys.argv[1:4]
    t = pd.read_csv(sampler_csv)
    wave = 0.5 * (t.wave_low + t.wave_hig).to_numpy()
    diff = (t.median_ppm - t.published_ppm).to_numpy()
    text = pathlib.Path(s4_ecf).read_text()
    start = text.index("mask_columns")
    listing = text[text.index("[", start) + 1 : text.index("]", start)]
    cols = sorted(int(c) for c in listing.replace("\n", " ").split(",") if c.strip())
    ds = xr.open_dataset(specdata, engine="h5netcdf")
    w1 = ds["wave_1d"].to_numpy()
    x = ds["x"].to_numpy()
    in_x = np.isin(x, cols)
    nmask = np.array([np.sum(in_x & (w1 >= a) & (w1 < b)) for a, b in zip(t.wave_low, t.wave_hig)])
    ncol = np.array([np.sum((w1 >= a) & (w1 < b)) for a, b in zip(t.wave_low, t.wave_hig)])
    red = wave >= RED_EDGE_UM
    blue = np.logical_not(red)
    i = int(np.argmax(np.abs(diff)))
    print(f"masked columns {len(cols)}; x range {x.min()}-{x.max()}")
    print(f"largest |diff| bin: {wave[i]:.3f} um {diff[i]:+.0f} ppm, masked {nmask[i]} of {ncol[i]} columns")
    for label, sel in (
        ("red, no masked column", red & (nmask == 0)),
        ("red, with masked columns", red & (nmask > 0)),
        ("blue, no masked column", blue & (nmask == 0)),
        ("blue, with masked columns", blue & (nmask > 0)),
    ):
        n = int(sel.sum())
        if n:
            print(f"{label:26s} n {n:3d}  mean diff {diff[sel].mean():+6.1f} +- {diff[sel].std() / np.sqrt(n):.1f} ppm")
    for k in np.flatnonzero(red):
        print(f"  {wave[k]:.3f} um  diff {diff[k]:+7.1f}  masked {nmask[k]}/{ncol[k]}")


if __name__ == "__main__":
    main()
