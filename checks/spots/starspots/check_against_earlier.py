"""Checks of tls_residual.py: the earlier script's inputs give its chi-squares, and ln B to sigma conversions.

Earlier values (its printed output, rerun unchanged): HD 189733b at Fu et al. (2024)'s dimming 6.9 + 21.0;
TOI-1130b at f 4%, 500 K cooler, 0.7 over 104; HAT-P-12b at f 4%, 500 K cooler, 24.4 (NIRISS) and 1.6 (G395M).
"""

import numpy as np
from scipy import optimize, stats

import tls_residual as T
from retrieval_framework import observations, run_setup, stellar

grid = stellar.load_grid(stellar.grid_path())
EARLIER_LOGG = 4.6
for spec, t_spot, t_phot, f_by_group in [
    ("hd189733b", 4250.0, 5050.0, {"F322W2": 0.016, "F444W": 0.043}),
    ("toi1130b", 3850.0, 4350.0, {"NIRISS": 0.04, "NRS1": 0.04, "NRS2": 0.04}),
    ("hatp12b", 4150.0, 4650.0, {"NIRISS": 0.04, "G395M": 0.04, "MIRI": 0.04}),
]:
    obs = observations.load_real_observations(run_setup.load_spec(T.SPEC_DIR / f"{spec}_all.yaml").cfg)
    log_s = T.bin_log_flux(grid, obs["wl_lo"], obs["wl_hi"], EARLIER_LOGG)
    out = {}
    for g, f in f_by_group.items():
        _, left = T.contamination(obs, log_s, grid, f, t_spot, t_phot)
        m = obs["group"] == g
        out[g] = round(float(np.sum((left[m] / obs["sigma"][m]) ** 2)), 2)
        if g == "F444W":
            for name, band in [("H2S", T.H2S_BAND_UM), ("SO2", T.SO2_BAND_UM)]:
                sub = {k: (v[m] if isinstance(v, np.ndarray) else v) for k, v in obs.items()}
                print("   F444W", name, [round(x, 1) for x in T.band_mean(sub, left[m], band)])
    print(spec, out, "total", round(sum(out.values()), 2))


def sigma_from_ln_b(ln_b: float) -> float:
    """Two-sided sigma for a Bayes factor through B = -1 / (e p ln p) (Sellke et al. 2001; Trotta 2008)."""
    p = optimize.brentq(lambda q: -1.0 / (np.e * q * np.log(q)) - np.exp(ln_b), 1e-300, np.exp(-1.0))
    return float(stats.norm.isf(p / 2.0))


for label, ln_b in [
    ("Kepler-12b varying heterogeneities vs static atmosphere", 2.2),
    ("Kepler-12b varying vs static heterogeneities", 3.3),
    ("Kepler-12b varying cloud fraction", 6.5),
    ("HAT-P-12b occulted spot in the NIRISS white light curve", 8.85),
    ("WASP-107b unocculted spots (paper: 5.2 sigma)", 11.62),
    ("HAT-P-26b TLS term", 0.28),
    ("HAT-P-30b contamination, Eureka! R100, if 1.65 is ln B", 1.65),
    ("HAT-P-30b contamination, Eureka! R100, if 1.65 is B", float(np.log(1.65))),
    ("WASP-52b unocculted spots (notes: ln B 5.7)", 5.7),
]:
    print(f"{label}: ln B {ln_b:.2f} -> {sigma_from_ln_b(ln_b):.2f} sigma")
print("3 sigma for 2 added parameters: delta chi2", round(float(stats.chi2.isf(2 * stats.norm.sf(3.0), 2)), 2))
