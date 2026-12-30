"""How far does each template setting move the WASP-15b spectrum, taken one at a time from the baseline?

usage: setting_steps_compare.py STEPS_DIR      (after lsq_depths.py has run on every step folder, arm both)
Each step is compared with the base run of the same detector, in the published bin errors: the weighted mean depth,
the scatter of the per-bin change, and the largest change of one bin with its wavelength.
"""

import pathlib
import sys

import numpy as np

root = pathlib.Path(sys.argv[1])
RECORD = pathlib.Path(__file__).resolve().parents[3] / "records" / "published_spectra" / "raw" / "zenodo_14779026"
PPM = 1e6

centre, _, _, err_lo, err_hi = np.loadtxt(
    RECORD / "transmission_spectra" / "Eureka_r1" / "WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat",
    unpack=True,
)
gap = int(np.argmax(np.diff(centre)))
rows = {"nrs1": slice(0, gap + 1), "nrs2": slice(gap + 1, None)}
error = 0.5 * (err_lo + err_hi)

print("step    det   mean change (ppm, sigma)   rms change (ppm)   largest bin (ppm, sigma, um)")
for folder in sorted(p for p in root.iterdir() if p.is_dir() and p.name not in ("base", "logs")):
    for det in ("nrs1", "nrs2"):
        step, base = (d / f"lsq_depths_R100_{det}_both.txt" for d in (folder, root / "base"))
        if not step.exists():
            continue
        wl, err = centre[rows[det]], error[rows[det]]
        diff = np.loadtxt(step) - np.loadtxt(base)
        weight = 1 / err**2
        mean, mean_err = np.sum(weight * diff) / weight.sum(), 1 / np.sqrt(weight.sum())
        worst = int(np.argmax(np.abs(diff / err)))
        print(
            f"{folder.name:7s} {det}  {mean * PPM:+7.1f} {mean / mean_err:+6.2f}"
            f"          {diff.std() * PPM:6.1f}          "
            f"{diff[worst] * PPM:+7.1f} {diff[worst] / err[worst]:+5.2f} {wl[worst]:.3f}"
        )
