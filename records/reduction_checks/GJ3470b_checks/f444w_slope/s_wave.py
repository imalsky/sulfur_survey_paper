"""F444W copy of the F322W2 trace's s_wave.py: which wavelength map Beatty et al.'s Table 4 sits on, by the
cross-reduction scan of records/reduction_checks/nircam_wavelength/cross_reduction_test.py, with our production
spectrum (Eureka!'s polynomial, a = 0) and the their-LD refit as the known reduction.
Run with python -I -B (the scan reads a CRDS download).
"""

import sys

import numpy as np
import pandas as pd

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path.insert(0, f"{PAPER}/records/reduction_checks/nircam_wavelength")
sys.path.insert(0, f"{PAPER}/records/reduction_checks/GJ3470b_checks/f444w_slope")
import cross_reduction_test as X  # noqa: E402
import fitlib as F  # noqa: E402

prod = F.production()
_, d_pub, e_pub = F.reference()
wave = prod.wave.to_numpy()
X.scan(
    "GJ 3470b Table 4 (Pegasus) against our production (a = 0)",
    "F444W",
    (wave, prod.d.to_numpy(), prod.e.to_numpy()),
    0.0,
    (wave, d_pub, e_pub),
)
ld = pd.read_csv(f"{PAPER}/records/reduction_checks/GJ3470b_checks/f444w_slope/logs/case_ld_theirs.csv")
X.scan(
    "GJ 3470b Table 4 (Pegasus) against our refit with their LD (a = 0)",
    "F444W",
    (wave, ld.d.to_numpy(), prod.e.to_numpy()),
    0.0,
    (wave, d_pub, e_pub),
)
dl = X.delta("F444W", wave)
print(f"old-map shift at our bin centres: {1e3 * dl.min():+.1f} to {1e3 * dl.max():+.1f} nm")
for lab, dd in (("production", prod.d.to_numpy()), ("their-LD refit", ld.d.to_numpy())):
    for a in (-0.1, 0.0, 1.0):
        p = wave + a * dl
        ok = (p >= wave.min()) & (p <= wave.max())
        d_o = np.interp(p[ok], wave, dd)
        s = F.bar_slope(wave[ok], d_o, prod.e.to_numpy()[ok], d_pub[ok], e_pub[ok])
        print(
            f"{lab}, a = {a:+.1f}: {ok.sum()} bins, bar slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} = "
            f"{s['n_sigma']:.2f}, median |r| {s['med_abs']:.3f}"
        )
