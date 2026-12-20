"""Two small numbers: the production bar at the wavelength scan's best shift (a = +0.05 of the old-map shift), and
the rows of their limb-darkening file that repeat at the blue end. Run with python -I (reads a CRDS download).
Writes logs/s_misc.log (stdout).
"""

import sys

import numpy as np

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path.insert(0, f"{PAPER}/records/reduction_checks/nircam_wavelength")
sys.path.insert(0, f"{PAPER}/records/reduction_checks/WASP-107b_checks/f322w2_slope")
import cross_reduction_test as X  # noqa: E402
import fitlib as F  # noqa: E402

prod = F.production()
_, d_pub, e_pub = F.reference()
wave = prod.wave.to_numpy()
dl = X.delta("F322W2", wave)
p = wave + 0.05 * dl
ok = (p >= wave.min()) & (p <= wave.max())
s = F.bar_slope(wave[ok], np.interp(p[ok], wave, prod.d.to_numpy()), prod.e.to_numpy()[ok], d_pub[ok], e_pub[ok])
print(
    f"production at a = +0.05: {ok.sum()} bins, slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} = {s['n_sigma']:.2f}"
)
u = F.q_to_u(F.their_ld_file())
tot = u.sum(1)
x = wave[6:20]
fit = np.polyval(np.polyfit(x, tot[6:20], 1), wave[:6])
print(
    f"their file: channels 0-5 ({wave[0]:.3f}-{wave[5]:.3f} um) repeat u = {u[0]}; u1+u2 there {tot[0]:.4f}, "
    f"a line through channels 6-19 extrapolates to {fit.min():.4f}-{fit.max():.4f}"
)
