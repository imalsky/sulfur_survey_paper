"""Quadratic limb-darkening coefficients on the record's 49 F322W2 bins, from ExoTiC-LD, as Eureka! 1.4 computes them.

usage: ld_coeffs.py PILOT_DIR LD_EXTRA_DIR OUT_DIR
PILOT_DIR is the pilot work folder (it holds record/, the record's Zenodo files); LD_EXTRA_DIR is the folder of
the extra ExoTiC-LD grids (the Stagger and MPS-ATLAS stellar models).
Writes OUT_DIR/ld_<variant>.csv (u1,u2 per bin) for each variant below and prints each against the record's own
table (exotic-ld_quad in its Stage 4 file). Variants: the record's stellar values on the Stagger grid; the survey's
values (records/planet_parameters/reduction_params.csv) on Stagger and on MPS-ATLAS set 1, each at the nearest node
(Eureka!'s call) and, for MPS-ATLAS, by ExoTiC-LD's trilinear interpolation. mu_min is 0.1 (the driver's minmu).
"""

import pathlib
import sys

import h5py
import numpy as np
from exotic_ld import StellarLimbDarkening

RECORD_LC = pathlib.Path("record/ZENODO/3_SPECTROSCOPIC_LIGHT_CURVES/NIRCam_F322W2/R100/S4_wasp39b_ap0_bg0_LCData.h5")
MODE = "JWST_NIRCam_F322W2"
MU_MIN = 0.1
RECORD_STAR = (0.0, 5512.0, 4.47)  # M/H, Teff, log g of the record's Stage 4 file
SURVEY_STAR = (0.01, 5485.0, 4.453)  # reduction_params.csv, WASP-39 b
VARIANTS = {
    "stagger_record": (RECORD_STAR, "stagger", "nearest"),
    "stagger_survey": (SURVEY_STAR, "stagger", "nearest"),
    "mps1_survey": (SURVEY_STAR, "mps1", "nearest"),
    "mps1_survey_tri": (SURVEY_STAR, "mps1", "trilinear"),
}


def main() -> None:
    """Compute and write every variant; print the differences from the record's table."""
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    out = pathlib.Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    with h5py.File(pathlib.Path(sys.argv[1]) / RECORD_LC) as f:
        lo, hi, rec = f["wave_low"][()], f["wave_hi"][()], f["exotic-ld_quad"][()]
    for name, ((mh, teff, logg), grid, interp) in VARIANTS.items():
        sld = StellarLimbDarkening(mh, teff, logg, grid, sys.argv[2], interpolate_type=interp, verbose=0)
        quad = np.array(
            [
                sld.compute_quadratic_ld_coeffs([a * 1e4, b * 1e4], MODE, mu_min=MU_MIN)
                for a, b in zip(lo, hi, strict=True)
            ]
        )
        np.savetxt(out / f"ld_{name}.csv", quad, delimiter=",", fmt="%.10f")
        d = quad - rec
        sys.stdout.write(
            f"{name:18s} minus record: u1 median {np.median(d[:, 0]):+.5f} (largest |d| {np.abs(d[:, 0]).max():.5f}),"
            f" u2 median {np.median(d[:, 1]):+.5f} (largest |d| {np.abs(d[:, 1]).max():.5f})\n"
        )


if __name__ == "__main__":
    main()
