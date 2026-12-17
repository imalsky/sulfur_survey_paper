"""Compare the depth tables of the WASP-166b test arms, bin by bin, blue against red.

Usage: arm_compare.py RESULTS_DIR SPECDATA_H5 ARM=S4_ECF [ARM=S4_ECF ...]

Each ARM names RESULTS_DIR/ARM.csv, a table written by arm_depths.py, and S4_ECF is the Stage 4
control file of that arm (its mask_columns list). SPECDATA_H5 is a Stage 3 spectra file of the
detector, for the wavelength of each column. Every row uses the bins that all arms hold with
finite depths. "clean" bins hold no masked column in any arm. Depths are in ppm and wavelengths
in microns; errors are the standard error of the unweighted mean.
"""

import itertools
import pathlib
import sys

import numpy as np
import pandas as pd
import xarray as xr

RED_EDGE_UM = 4.6  # the excess over the published spectrum starts here
EDGE_TOL_UM = 1.0e-4  # two bins are the same bin when their lower edges agree to this
BANDS_UM = (2.8, 3.4, 4.0, 4.6, 5.2)  # for the comparison with the estimator bias of ld_rule_test.py


def masked_columns(s4_ecf: pathlib.Path) -> list[int]:
    """Return the detector columns listed under mask_columns in a Stage 4 control file."""
    text = s4_ecf.read_text()
    start = text.index("mask_columns")
    listing = text[text.index("[", start) + 1 : text.index("]", start)]
    return sorted(int(c) for c in listing.replace("\n", " ").split(",") if c.strip())


def summary(label: str, wave: np.ndarray, diff: np.ndarray) -> str:
    """Return the mean difference over all, blue and red bins, and the slope with wavelength."""
    parts = [f"{label:<34s}"]
    for name, keep in (("all", wave > 0), ("blue", wave < RED_EDGE_UM), ("red", wave >= RED_EDGE_UM)):
        d = diff[keep]
        parts.append(f"{name} {d.mean():+7.1f} +- {d.std(ddof=1) / np.sqrt(d.size):4.1f} ({d.size:3d})")
    coeffs, cov = np.polyfit(wave, diff, 1, cov=True)
    parts.append(f"slope {coeffs[0]:+6.1f} +- {np.sqrt(cov[0, 0]):4.1f} ppm/um")
    return "  ".join(parts)


def bands(label: str, wave: np.ndarray, diff: np.ndarray) -> str:
    """Return the mean difference in each wavelength band of BANDS_UM."""
    parts = [f"{label:<34s}"]
    for low, high in itertools.pairwise(BANDS_UM):
        d = diff[(wave >= low) & (wave < high)]
        parts.append(f"{low:.1f}-{high:.1f} um {d.mean():+6.1f} +- {d.std(ddof=1) / np.sqrt(d.size):4.1f}")
    return "  ".join(parts)


def main() -> None:
    """Print each arm against the published depths, then each pair of arms, on common bins."""
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    folder = pathlib.Path(sys.argv[1])
    spec = xr.open_dataset(sys.argv[2], engine="h5netcdf")
    col_wave, col_x = spec["wave_1d"].to_numpy(), spec["x"].to_numpy()
    names, tables, masks = [], [], []
    for item in sys.argv[3:]:
        name, ecf = item.split("=", 1)
        names.append(name)
        tables.append(pd.read_csv(folder / f"{name}.csv"))
        masks.append(masked_columns(pathlib.Path(ecf)))
        print(f"{name}: {len(tables[-1])} bins, {len(masks[-1])} masked columns")

    ref = tables[0]
    keep = np.ones(len(ref), bool)
    rows = []
    for table in tables:
        index = np.array([np.argmin(np.abs(table.wave_low.to_numpy() - low)) for low in ref.wave_low])
        match = np.abs(table.wave_low.to_numpy()[index] - ref.wave_low.to_numpy()) < EDGE_TOL_UM
        finite = np.isfinite(table.fixed_ppm.to_numpy()[index]) & np.isfinite(table.free_ppm.to_numpy()[index])
        keep &= match & finite
        rows.append(index)
    low, high = ref.wave_low.to_numpy()[keep], ref.wave_hig.to_numpy()[keep]
    wave = 0.5 * (low + high)
    any_masked = np.zeros(wave.size, bool)
    for cols in masks:
        in_mask = np.isin(col_x, cols)
        any_masked |= np.array([np.any(in_mask & (col_wave >= a) & (col_wave < b)) for a, b in zip(low, high)])
    clean = np.logical_not(any_masked)
    print(
        f"common bins {wave.size}, clean {int(clean.sum())}, with a masked column in some arm {int(any_masked.sum())}"
    )
    published = ref.published_ppm.to_numpy()[keep]
    fixed = {n: t.fixed_ppm.to_numpy()[i][keep] for n, t, i in zip(names, tables, rows)}
    free = {n: t.free_ppm.to_numpy()[i][keep] for n, t, i in zip(names, tables, rows)}

    for title, sel in (("clean bins", clean), ("all common bins", wave > 0)):
        print(f"\n== {title}: fixed limb darkening, arm minus published")
        for name in names:
            print(summary(name, wave[sel], (fixed[name] - published)[sel]))
        print(f"== {title}: free limb darkening (least squares), arm minus published")
        for name in names:
            print(summary(name, wave[sel], (free[name] - published)[sel]))
            print(bands("  by band", wave[sel], (free[name] - published)[sel]))
        print(f"== {title}: fixed limb darkening, arm minus arm")
        for a, b in itertools.combinations(names, 2):
            print(summary(f"{a} - {b}", wave[sel], (fixed[a] - fixed[b])[sel]))
            print(bands("  by band", wave[sel], (fixed[a] - fixed[b])[sel]))


if __name__ == "__main__":
    main()
