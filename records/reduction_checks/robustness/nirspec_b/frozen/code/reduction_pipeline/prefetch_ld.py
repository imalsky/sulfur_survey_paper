"""Write the stellar model Eureka! reads at Stage 4 (`custom_si_grid`): an ExoTiC-LD grid interpolated to the star.

usage: prefetch_ld.py DIR GRID M_H TEFF LOGG MODE OUT    (run by reduce.py under `timeout`)

Eureka! 1.4 builds ExoTiC-LD's model with no `interpolate_type` (generate_LD.py:102-103), so it takes the nearest
grid node. Here ExoTiC-LD interpolates the grid trilinearly to the star, and Eureka! reads the result as a custom
model; it still integrates each bin and fits the law itself. A host the grid does not bracket is refused:
ExoTiC-LD would fall back to the nearest node (ld_grids.py:94-102). ExoTiC-LD fetches a grid or throughput file
missing from DIR from its server (REMOTE).
"""

import sys
from pathlib import Path

import numpy as np
from exotic_ld import StellarLimbDarkening
from exotic_ld.ld_grids import StellarGrids

REMOTE = "https://www.star.bris.ac.uk/exotic-ld-data"  # ExoTiC-LD 3.2.1's server, ld_computation.py:94
DATA_VERSION = ""  # ExoTiC-LD 3.2.1's name for its default data release, ld_computation.py:96-97
INTERPOLATION = "trilinear"
AA_PER_UM = 1e4  # ExoTiC-LD works in angstroms; Eureka!'s custom file is in microns (generate_LD.py:85-86)


def interpolated_model(direc: str, grid: str, mh: float, teff: int, logg: float) -> tuple[np.ndarray, ...]:
    """Return one ExoTiC-LD grid interpolated to a star, as ExoTiC-LD's `trilinear` setting makes it.

    Parameters
    ----------
    direc : str
        ExoTiC-LD data folder.
    grid : str
        ExoTiC-LD grid name, for example "mps1".
    mh, teff, logg : float, int, float
        [M/H] in dex, Teff in K (an integer, as StellarLimbDarkening casts it), log g in cgs dex.

    Returns
    -------
    wavelengths : ndarray [nwave]
        Angstroms.
    mus : ndarray [nmu]
        mu values in the grid's order, from 1 down.
    intensity : ndarray [nwave, nmu]
        Specific intensity.
    """
    sg = StellarGrids(mh, teff, logg, grid, direc, REMOTE, DATA_VERSION, INTERPOLATION, 1)
    if sg._get_surrounding_grid_cuboid() is None:
        raise ValueError(
            f"the ExoTiC-LD {grid} grid does not bracket M_H={mh}, Teff={teff}, logg={logg}, so it cannot "
            "interpolate there and would take the nearest node; check the star's numbers in targets.toml"
        )
    return sg.get_stellar_data()


def write_intensity_file(
    path: Path, wavelengths: np.ndarray, mus: np.ndarray, intensity: np.ndarray, header: str
) -> None:
    """Write a model in the layout Eureka! reads for `custom_si_grid` (generate_LD.py:81-100).

    The layout: one header line; the mu values, increasing; one row per wavelength, in microns, then the intensities
    in the same mu order. Eureka! flips both mu axes back on reading, so the model reaches ExoTiC-LD as given.
    """
    with path.open("w") as f:
        f.write(f"# {header}\n")
        f.write(" ".join(f"{m:.17g}" for m in mus[::-1]) + "\n")
        np.savetxt(f, np.column_stack([wavelengths / AA_PER_UM, intensity[:, ::-1]]), fmt="%.17g")


def main() -> None:
    """Interpolate the grid to the star, write the intensity file and make sure the mode's throughput is on disk."""
    direc, grid, mh, teff, logg, mode, out = sys.argv[1:8]
    star = (float(mh), int(float(teff)), float(logg))
    wavelengths, mus, intensity = interpolated_model(direc, grid, *star)
    sld = StellarLimbDarkening(
        ld_model="custom",
        ld_data_path=direc,
        custom_wavelengths=wavelengths,
        custom_mus=mus,
        custom_stellar_model=intensity,
    )
    sld._read_sensitivity_data(mode)
    header = f"ExoTiC-LD {grid}, {INTERPOLATION} to M_H={star[0]} Teff={star[1]} logg={star[2]}"
    write_intensity_file(Path(out), wavelengths, mus, intensity, header)
    print("PREFETCH_OK", out)


if __name__ == "__main__":
    main()
