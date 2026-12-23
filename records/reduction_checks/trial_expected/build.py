"""Write the spectra trial_check.py expects of the trial visits, WASP-39b's four (usage: build.py SHADOW MIRI_VISIT).

SHADOW holds a folder a visit with the orbit.json that planet_orbit.py gave on the present light curves. NIRSpec, NIRCam
and NIRISS: the present light curves fitted by least squares at that orbit; NIRISS also gets the simulated effect of the
neighbour star, which the present light curves hold (soss_field_stars/one_over_f_WASP-39b.csv). The NIRCam row step has
no prediction on this visit: on three others it moves the spectrum by -11 to +9 ppm, inside the limits. MIRI_VISIT: the
visit's folder in a test copy fitted with the whole MIRI recipe but the 390 Hz step, which moves a half-micron band by 3
ppm at most (miri_settling/emi_step.log). Run with the Eureka! Python -E -s.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PAPER = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER / "code" / "reduction_pipeline"))
from compare import fitted_rp  # noqa: E402
from least_squares_fit import fit_channels  # noqa: E402
from reduce import WHITE_BASELINE_KEYS, detectors, load_settings, topdir_of  # noqa: E402

OUT = PAPER / "data" / "inhouse_reductions" / "trial_expected"
OUT.mkdir(exist_ok=True)
MIRI_KEPT = 10000  # steps kept of the test copy's chains, which had 12000


def write(s, det, f, rp):
    """Write one detector's expected spectrum in the survey format."""
    table = {"wave": 0.5 * (f["wave_low"] + f["wave_hig"]), "wave_low": f["wave_low"], "wave_hig": f["wave_hig"]}
    table |= {"rp/rs": rp, "rp/rs_err_low": f["err_lo"], "rp/rs_err_hih": f["err_hi"]}
    name = f"{s['mode']}_{det.upper()}_R100.csv"
    pd.DataFrame(table).to_csv(OUT / name)
    print(name, len(f))


stars = pd.read_csv(PAPER / "records/reduction_checks/soss_field_stars/one_over_f_WASP-39b.csv")
shadow, miri = map(Path, sys.argv[1:3])
for visit in ("WASP-39b", "WASP-39b_F322W2", "WASP-39b_SOSS"):
    orbit = json.loads((shadow / visit / "orbit.json").read_text())
    for det in detectors(visit):
        s = load_settings(visit, det)
        # the present records were made before these settings were saved; they are off in all three modes
        orbit["detectors"][det]["baseline"] |= {k: s[k] for k in WHITE_BASELINE_KEYS}
        f = fit_channels(s, topdir_of(visit), "sci", orbit)
        rp = f["rp"]
        if visit == "WASP-39b_SOSS":
            t = stars[stars["order"] == int(det[-1])]
            wave = 0.5 * (f["wave_low"] + f["wave_hig"])
            left_in = np.interp(wave, 0.5 * (t["wl_lo"] + t["wl_hi"]), t["star_left_in_ppm"]) * 1e-6
            rp = np.sqrt(rp**2 - left_in)
        write(s, det, f, rp)
s = load_settings("WASP-39b_MIRI_LRS", "mirimage")
f = fitted_rp(miri, "mirimage", "sci", s["nwalkers"], MIRI_KEPT)
write(s, "mirimage", f, f["rp"])
