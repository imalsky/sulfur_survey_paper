"""Sky left in the out-of-transit frames after the background step (before the integration-level 1/f step), rows 235-249, by column range."""
import sys
from pathlib import Path
import numpy as np
A = Path(__file__).resolve().parent
m = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy")
for v in sys.argv[1:]:
    for a in ("one", "two"):
        for t in ("after_bkg", "after_1f"):
            f = np.load(A / v / a / f"oot_{t}.npy")
            print(v, a, t, "  ".join(f"x{lo}-{hi}: {np.nanmedian(f[235:250, lo:hi]):+.3f} ({100*np.nanmedian(f[235:250, lo:hi])/np.median(m[235:250, lo:hi]):+.1f} % of model)" for lo, hi in ((350, 550), (560, 660), (715, 750), (750, 850), (850, 950))))
