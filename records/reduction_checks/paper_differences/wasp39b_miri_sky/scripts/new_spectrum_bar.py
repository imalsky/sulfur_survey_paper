"""Pass bar of the corrected WASP-39b MIRI spectrum against Powell et al. 2024, as published and with the sky left in it added back.

usage: new_spectrum_bar.py OUT_DIR   (from any folder, with the Eureka! Python)
The sky's effect per bin is the survey's prediction from blank-sky exposures (notes.md "MIRI sky light under the trace"), so nothing here
is fitted to the two spectra.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

PAPER = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(PAPER / "code/reduction_pipeline"))

import compare  # noqa: E402
from reduce import load_settings  # noqa: E402

TARGET = "WASP-39b_MIRI_LRS"
SKY_UM = [5.5, 6.5, 7.5, 8.5, 9.5]
SKY_PPM = [40, 89, 121, 225, 279]  # predicted depth lost to the sky, in 1 um bins

s = load_settings(TARGET, "mirimage")
top = PAPER / "data/inhouse_reductions" / TARGET
pub = pd.read_csv(s["pub_file"])
wave = 0.5 * (pub["wave_low"] + pub["wave_hig"])
fixed = pub.copy()
fixed["rp/rs"] = np.sqrt(pub["rp/rs"] ** 2 + 1e-6 * np.interp(wave, SKY_UM, SKY_PPM))
out = Path(sys.argv[1])
fixed.to_csv(out / "powell_sky_added.csv", index=False)
for name, f in (("as published", s["pub_file"]), ("sky added back", str(out / "powell_sky_added.csv"))):
    g = compare.group_bar(top, "mirimage", f, s["nwalkers"], s["nsteps"] - s["nburn"], s["fit_band_um"])
    print(f"{name}: median {g['median_abs_resid_sigma']:.3f}, beyond 2 sigma {g['fraction_beyond_2sigma']:.3f}, error ratio "
          f"{g['median_error_ratio_ours_over_published']:.3f}, slope {g['slope_ppm_per_um']:.1f} +- "
          f"{g['slope_err_scaled_ppm_per_um']:.1f} ppm/um ({g['slope_over_scaled_err']:.2f}), offset {g['offset_ppm']:.0f} ppm")
