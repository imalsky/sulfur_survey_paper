"""Review spot check of stg_STEP_vs_STG and stg_A_vs_STG on WASP-107b SOSS order 1, bin 1.48808-1.50303 um.

usage: review_stagger_spot.py {integral,samplemean}   (Eureka! Python -E -s)

Stagger is averaged over the driver's intervals either as the integral mean of the linear model on a fine grid
(integral) or as the mean of its samples in each interval (samplemean, the author's soss_miri_step.py averaging).
logs/review_stagger_spot.log holds both runs, integral first.
"""

import sys
from pathlib import Path

import numpy as np
from exotic_ld import StellarLimbDarkening
from exotic_ld.ld_laws import quadratic_ld_law

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[3] / "code" / "reduction_pipeline")]
import ld_repairs  # noqa: E402
import prefetch_ld  # noqa: E402
import reduce  # noqa: E402
import soss_ld_check as chk  # noqa: E402  (settings and the batman bias)

averaging = sys.argv[1]
SHIPPED = StellarLimbDarkening._integrate_I_mu
s = reduce.load_settings("WASP-107b_SOSS", "order1")
direc, mode = s["exotic_ld_direc"], s["ld_mode"]
star = (float(s["feh"]), int(float(s["teff"])), float(s["logg"]))
a, b = 1.4880785697063115e4, 1.5030341332209478e4
w, mus, it = prefetch_ld.interpolated_model(direc, reduce.LD_GRID, *star)
st = StellarLimbDarkening(*star, "stagger", direc, verbose=0)
sw, smu, si = (np.asarray(x, float) for x in (st.stellar_wavelengths, st.mus, st.stellar_intensities))
tw, tp = st._read_sensitivity_data(mode)
print("stagger spacing near bin (A):", np.unique(np.round(np.diff(sw[(sw > a - 500) & (sw < b + 500)]), 3))[:8])
k = np.flatnonzero((w > 8000) & (w < 17000))
rows = w[k]
ld_repairs.repair_ld_integration()


def fitq(i_mu, m):
    """ExoTiC-LD's quadratic fit to a given I(mu)."""
    s_ = StellarLimbDarkening(
        ld_data_path=direc,
        ld_model="custom",
        custom_wavelengths=w,
        custom_mus=m,
        custom_stellar_model=np.ones((w.size, m.size)),
    )
    s_.I_mu = i_mu
    return np.asarray(s_._fit_ld_law(quadratic_ld_law, chk.MU_MIN, False))


# truth: full-resolution Stagger times the throughput on a fine grid, both linear
x = np.linspace(a, b, 400001)
i_true = np.array([np.trapz(np.interp(x, tw, tp) * np.interp(x, sw, si[:, j]), x) for j in range(smu.size)])
u_true = fitq(i_true / i_true[0], smu)
# the driver's edges, by the same recursion from 9000 A
kk = int(np.searchsorted(w, 9000.0))
e = np.empty(w.size + 1)
e[kk] = 9000.0
for i in range(kk, w.size):
    e[i + 1] = 2 * w[i] - e[i]
ek = e[np.r_[k, k[-1] + 1]]
avg = []
for lo_, hi_ in zip(ek[:-1], ek[1:], strict=True):
    if averaging == "integral":
        xx = np.linspace(lo_, hi_, 2001)
        avg.append([np.trapz(np.interp(xx, sw, si[:, j]), xx) / (hi_ - lo_) for j in range(smu.size)])
    else:
        avg.append(si[(sw >= lo_) & (sw < hi_)].mean(axis=0))
avg = np.array(avg)
sa = StellarLimbDarkening(
    ld_data_path=direc, ld_model="custom", custom_wavelengths=rows, custom_mus=smu, custom_stellar_model=avg
)
u_step = np.asarray(sa.compute_quadratic_ld_coeffs([a, b], mode, mu_min=chk.MU_MIN))
StellarLimbDarkening._integrate_I_mu = SHIPPED
u_ship = np.asarray(sa.compute_quadratic_ld_coeffs([a, b], mode, mu_min=chk.MU_MIN))
bias, _, _ = chk.make_bias(s, "WASP-107b_SOSS")
print("u_true", u_true.round(5), "u_step", u_step.round(5), "u_shipped", u_ship.round(5))
print(
    f"stg_STEP_vs_STG {bias(u_true, u_step):.2f} ppm (author 17.02); stg_A_vs_STG {bias(u_true, u_ship):.2f} ppm "
    "(author -3.95)"
)
