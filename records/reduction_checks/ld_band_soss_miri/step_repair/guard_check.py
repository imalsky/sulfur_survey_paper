"""The step repair's refusals on a real host model, and the bands it accepts.

usage: guard_check.py   (Eureka! Python -E -s; a 5500 K, log g 4.5, solar host)

A band past 10.04 um, a band in the far UV, and a model missing the anchor row are refused; bands across 0.37-10 um
are accepted.
"""

import sys
from pathlib import Path

import numpy as np
from exotic_ld import StellarLimbDarkening

P = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(P / "code" / "reduction_pipeline"))
import ld_repairs  # noqa: E402
import prefetch_ld  # noqa: E402
import reduce  # noqa: E402

direc = str(P / "data" / "reduction_reference_files" / "exotic_ld_data")
w, mus, it = prefetch_ld.interpolated_model(direc, reduce.LD_GRID, 0.0, 5500, 4.5)
ld_repairs.repair_ld_integration()
flat = (np.array([500.0, 300000.0]), np.array([1.0, 1.0]))


def try_band(sld, a, b):
    """Accepted, or the refusal's first words."""
    try:
        sld.compute_quadratic_ld_coeffs([a, b], "custom", *flat, mu_min=0.1)
        return "accepted"
    except ValueError as e:
        return "refused: " + str(e)[:110]


full = StellarLimbDarkening(
    ld_data_path=direc, ld_model="custom", custom_wavelengths=w, custom_mus=mus, custom_stellar_model=it, verbose=0
)
for a, b in (
    (100300, 100600),
    (1500, 1600),
    (3000, 3100),
    (3600, 3700),
    (3700, 3800),
    (6000, 6100),
    (9990, 10100),
    (31900, 32100),
    (63900, 64300),
    (99000, 100300),
):
    print(f"full model {a}-{b} A: {try_band(full, a, b)}")
sub = w > 20000
part = StellarLimbDarkening(
    ld_data_path=direc,
    ld_model="custom",
    custom_wavelengths=w[sub],
    custom_mus=mus,
    custom_stellar_model=it[sub],
    verbose=0,
)
print("model without the anchor, 40000-40500 A:", try_band(part, 40000, 40500))
