"""Which wavelength map Welbanks et al.'s Eureka! table sits on: the cross-reduction scan of
records/reduction_checks/nircam_wavelength/cross_reduction_test.py, with our production spectrum (Eureka!'s
polynomial, a = 0) and the their-recipe refit as the known reduction. Run with python -I (the scan reads a CRDS
download). Writes logs/s_wave.log (stdout).
"""

import sys

import numpy as np
import pandas as pd

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
HERE = f"{PAPER}/records/reduction_checks/WASP-107b_checks/f322w2_slope"
sys.path.insert(0, f"{PAPER}/records/reduction_checks/nircam_wavelength")
sys.path.insert(0, HERE)
import cross_reduction_test as X  # noqa: E402
import fitlib as F  # noqa: E402

prod = F.production()
_, d_pub, e_pub = F.reference()
wave = prod.wave.to_numpy()
X.scan(
    "WASP-107b Welbanks Eureka! against our production (a = 0)",
    "F322W2",
    (wave, prod.d.to_numpy(), prod.e.to_numpy()),
    0.0,
    (wave, d_pub, e_pub),
)
ea = pd.read_csv(f"{HERE}/logs/case_eureka_all.csv")
X.scan(
    "WASP-107b Welbanks Eureka! against our refit with their recipe (a = 0)",
    "F322W2",
    (wave, ea.d.to_numpy(), prod.e.to_numpy()),
    0.0,
    (wave, d_pub, e_pub),
)
dl = X.delta("F322W2", wave)
print(f"old-map shift at our bin centres: {1e3 * dl.min():+.1f} to {1e3 * dl.max():+.1f} nm")
for lab, dd in (("production", prod.d.to_numpy()), ("their-recipe refit", ea.d.to_numpy())):
    for a in (-0.1, 0.0, 1.0):
        p = wave + a * dl
        ok = (p >= wave.min()) & (p <= wave.max())
        d_o = np.interp(p[ok], wave, dd)
        s = F.bar_slope(wave[ok], d_o, prod.e.to_numpy()[ok], d_pub[ok], e_pub[ok])
        print(
            f"{lab}, a = {a:+.1f}: {ok.sum()} bins, bar slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} = "
            f"{s['n_sigma']:.2f}, median |r| {s['med_abs']:.3f}"
        )
