"""Which numbers of Alderson et al. 2023, Extended Data Table 3, are in the wrong row: H2O or CO2.

    python alderson_table3.py

Prints the sigma of each printed ln B, then the chi-square of the paper's released best model with one gas taken out,
against its spectrum, with a constant depth free as in any refit.
"""

import h5py
import numpy as np
from wasp39b_gap import RELEASE, ArraysOnly, _ascending

from gas_removal import sigma_from_ln_b  # isort: skip  (wasp39b_gap sets its path)

PRINTED = {"H2O": (402.6, 21.5), "CO2": (229.0, 28.5), "SO2": (9.7, 4.8)}  # ln B, sigma

for gas, (ln_b, sigma) in PRINTED.items():
    print(f"{gas}: ln B {ln_b} is {sigma_from_ln_b(ln_b):.1f} sigma; printed {sigma}")

with (RELEASE / "4_THEORY/fitted-models-PICASO-7Sep2022-Batalha-Fig4.pk").open("rb") as f:
    models = ArraysOnly(f, encoding="latin1").load()["cldy"]
with h5py.File(RELEASE / "3_TRANSMISSION_SPECTRA/transit-spectrum-W39b-G395H-10pix_weighted-average.nc") as f:
    wavelength, depth, error = (f[key][:] for key in ("central_wavelength", "transit_depth", "transit_depth_error"))
chi2 = {}
for name in ("full_spec", *PRINTED):
    residual = depth - np.interp(wavelength, *_ascending(*models[name][:2]))
    residual -= np.average(residual, weights=error**-2)
    chi2[name] = float(((residual / error) ** 2).sum())
for gas in PRINTED:
    print(f"without {gas}: chi-square {chi2[gas]:.0f}, {chi2[gas] - chi2['full_spec']:.0f} above the full model")
