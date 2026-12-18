"""Step 2: limb darkening.

Stagger (Zhang et al. 2025's grid, ExoTiC-LD) against our MPS-ATLAS set 1, fixed or u2 free.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib import PAPER, Fitter, bar_slope, fixed_slope, load  # noqa: E402

OUT = str(Path(__file__).resolve().parent / "logs")
LDDIR = f"{PAPER}/data/reduction_reference_files/exotic_ld_data"
MPS_FILE = f"{PAPER}/data/inhouse_reductions/HD189733b_F444W/ecf/nrcalong/s4_pub/S4_mps1_interpolated_intensity.txt"
AA = 1e4
F444_FIT_FROM_AA, F444_TO_AA, F444_DEG, F444_NPTS = 42000, 50450, 7, 1000  # Eureka! 1.4 generate_LD.py extension

base = pd.read_csv(f"{OUT}/s1_baseline.csv")
lc = load()
lo, hi = lc["wave_low"] * AA, lc["wave_hi"] * AA


def ext_throughput(sld):
    """The F444W throughput with Eureka!'s polynomial extension to the red."""
    tw, tp = sld._read_sensitivity_data("JWST_NIRCam_F444")
    use = tw > F444_FIT_FROM_AA
    wav = np.linspace(tw[-1], F444_TO_AA, F444_NPTS)
    e = np.polyval(np.polyfit(tw[use], tp[use], deg=F444_DEG), wav)
    e[e < 0] = 0
    return np.append(tw, wav), np.append(tp, e)


def quad(sld, extended, mu_min=0.1):
    """Quadratic coefficients of each bin, on the extended or the shipped throughput."""
    if extended:
        cw, ct = ext_throughput(sld)
        return np.array(
            [sld.compute_quadratic_ld_coeffs([a, b], "custom", cw, ct, mu_min=mu_min) for a, b in zip(lo, hi)]
        )
    return np.array(
        [sld.compute_quadratic_ld_coeffs([a, b], "JWST_NIRCam_F444", mu_min=mu_min) for a, b in zip(lo, hi)]
    )


stag = StellarLimbDarkening(-0.02, 5052, 4.49, "stagger", LDDIR)
print(
    "Stagger node used: Teff/logg/M_H as ExoTiC-LD nearest:",
    getattr(stag, "M_H", None),
    getattr(stag, "Teff", None),
    getattr(stag, "logg", None),
)
mps_mus = np.flip(np.genfromtxt(MPS_FILE, skip_header=1, max_rows=1))
mps_rows = np.genfromtxt(MPS_FILE, skip_header=2, usecols=[0]) * AA
mps_int = np.flip(np.genfromtxt(MPS_FILE, skip_header=2)[:, 1:], axis=1)
mps = StellarLimbDarkening(
    ld_data_path=LDDIR, ld_model="custom", custom_wavelengths=mps_rows, custom_mus=mps_mus, custom_stellar_model=mps_int
)
u_mps_ext = quad(mps, True)
print("MPS recomputed (extended) minus Stage 4 file: max |du| =", np.abs(u_mps_ext - lc["ld_quad"]).max())
u_stag = quad(stag, False)
u_stag_ext = quad(stag, True)
u_stag_mu0 = quad(stag, False, mu_min=0.0)
print("Stagger standard minus extended throughput: max |du| =", np.abs(u_stag - u_stag_ext).max())

wave = base.wave.to_numpy()
sig = base.sigma_bar.to_numpy()
d0 = base.d_lsq.to_numpy()
cases = {
    "stagger_fixed": dict(u=u_stag, fit_u2=False),
    "stagger_mu0_fixed": dict(u=u_stag_mu0, fit_u2=False),
    "mps_u2free": dict(u=lc["ld_quad"], fit_u2=True),
    "stagger_u2free": dict(u=u_stag, fit_u2=True),
    "mps_both_free": dict(u=lc["ld_quad"], fit_u2=True, fit_u1=True),
}
res = {
    "wave": wave,
    "u1_mps": lc["ld_quad"][:, 0],
    "u2_mps": lc["ld_quad"][:, 1],
    "u1_stag": u_stag[:, 0],
    "u2_stag": u_stag[:, 1],
}
for name, c in cases.items():
    d, u2f, e = [], [], []
    for i in range(len(wave)):
        F = Fitter(lc["t"], lc["flux"][i], lc["err"][i], c["u"][i])
        v = F.fit(fit_u2=c["fit_u2"], fit_u1=c.get("fit_u1", False))
        d.append(v["rp"] ** 2 * 1e6)
        e.append(2 * v["rp"] * v["rp_err"] * 1e6)
        u2f.append(v.get("u2", c["u"][i][1]))
    d, e = np.array(d), np.array(e)
    res[f"d_{name}"] = d
    res[f"e_{name}"] = e
    res[f"u2_{name}"] = np.array(u2f)
    sl = fixed_slope(wave, d - d0, sig)
    s = bar_slope(wave, d, base.e_emcee.to_numpy(), base.d_pub.to_numpy(), base.e_pub.to_numpy())
    print(
        f"{name:20s} delta mean {np.mean(d - d0):+7.1f} ppm, delta slope {sl:+7.2f} ppm/um "
        f"({sl / 8.5:+.2f} x 8.5); full bar slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} "
        f"= {s['n_sigma']:.2f}; median lsq err {np.median(e):.1f} ppm (base {np.median(base.e_lsq):.1f})"
    )
r = pd.DataFrame(res)
r.to_csv(f"{OUT}/s2_ld.csv", index=False)
pd.set_option("display.width", 250)
print(r[[c for c in r.columns if not c.startswith("e_")]].round(4).to_string())
