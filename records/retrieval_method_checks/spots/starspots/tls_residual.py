"""Unocculted-spot signal left on each survey planet's fitted bins after one free constant per group.

For each planet the fitted bins come from the survey spec through the retrieval's own loader. A spot case
(covering fraction, spot temperature) gives the transit light source factor eps per bin from the PHOENIX grid of
``retrieval_framework.stellar``. The contamination is D (1 - 1/eps); a weighted mean per group is removed (the
radius and the group offsets absorb it); what is left is reported as chi-square and as band means.

Spot cases: Rackham et al. (2019, arXiv:1812.06184) Table 4 (spots model, mean covering fraction for the spectral
type), twice that, and its +1 sigma upper value; the spot temperature is their Eq. 1 on the host's Teff.
The model is cool spots only: no faculae term. Run from the vulcan-retrieval folder (the specs name their inputs
relative to it): JAX_PLATFORMS=cpu <root venv python> <this file>; it writes tls_residual.csv beside this file.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from retrieval_framework import observations, run_setup, stellar

SPEC_DIR = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/runs/survey")
OUT = Path(__file__).with_name("tls_residual.csv")
H2S_BAND_UM = (3.7, 4.0)
SO2_BAND_UM = (4.0, 4.1)
SO2_FLANKS_UM = ((3.9, 4.0), (4.1, 4.2))  # continuum beside the SO2 band, for the band's depth against its neighbours
PPM = 1.0e6


@dataclass(frozen=True)
class Host:
    """A host star: Teff (K) and log g (cgs) from the NASA Exoplanet Archive composite table."""

    spec: str
    sptype: str
    teff_k: float
    logg: float
    f_spot: float  # Rackham+2019 Table 4, spots model, mean covering fraction for the spectral type
    f_spot_upper: float  # the same table's mean plus its upper 1 sigma


# Spectral types: the archive's, or (marked "by Teff") the Rackham Table 1 type nearest in Teff.
HOSTS = {
    "WASP-39b": Host("wasp39b", "G8 (by Teff)", 5485.0, 4.453, 0.010, 0.027),
    "HAT-P-12b": Host("hatp12b", "K4", 4650.0, 4.610, 0.014, 0.040),
    "TOI-1130b": Host("toi1130b", "K6-K7 (K7 used)", 4360.0, 4.550, 0.021, 0.055),
    "WASP-166b": Host("wasp166b", "F9", 6050.0, 4.340, 0.002, 0.005),
    "WASP-94Ab": Host("wasp94ab", "F8", 6170.0, 4.270, 0.001, 0.003),
    "WASP-96b": Host("wasp96b", "G8", 5540.0, 4.420, 0.010, 0.027),
    "Kepler-12b": Host("kepler12b", "G0 (by Teff)", 5947.0, 4.175, 0.003, 0.008),
    "HAT-P-26b": Host("hatp26b", "K1", 5079.0, 4.560, 0.017, 0.050),
    "HAT-P-30b": Host("hatp30b", "F7", 6304.0, 4.360, 0.001, 0.002),
    "NGTS-2b": Host("ngts2b", "F5", 6478.0, 4.197, 0.001, 0.002),
    "WASP-15b": Host("wasp15b", "F7", 6300.0, 4.350, 0.001, 0.002),
    "WASP-127b": Host("wasp127b", "G5 (by Teff)", 5620.0, 4.180, 0.007, 0.017),
    "HD 189733b": Host("hd189733b", "K2", 5052.0, 4.490, 0.017, 0.046),
    "HD 209458b": Host("hd209458b", "G0", 6091.0, 4.450, 0.003, 0.008),
}

# Cases a paper states: (label, covering fraction or one per group, spot temperature K, photosphere K or None for
# the host's Teff). HD 189733b: Fu et al. (2024, arXiv:2407.06163) correct for 1% (F322W2) and 2.7% (F444W) dimming
# at 4250 K; the fractions are the earlier check's (dimming over a visible contrast of about 0.63), and its 5050 K.
PAPER_CASES = {
    "HD 189733b": [("Fu+2024 correction: f 1.6% / 4.3%, 4250 K", {"F322W2": 0.016, "F444W": 0.043}, 4250.0, 5050.0)],
    "WASP-96b": [("Radica+2026 alternative: f 5%, 3900 K", 0.05, 3900.0, None)],
    "TOI-1130b": [("WASP-107 (Krishnamurthy+2025): f 4.74%, 982 K cooler", 0.0474, 4360.0 - 982.0, None)],
    "HAT-P-12b": [("WASP-107 (Krishnamurthy+2025): f 4.74%, 982 K cooler", 0.0474, 4650.0 - 982.0, None)],
}


def rackham_spot_temperature(t_phot_k: float) -> float:
    """Spot temperature, K, of Rackham et al. (2019) Eq. 1."""
    return 0.418 * t_phot_k + 1620.0


def bin_log_flux(grid: stellar.StellarGrid, lo_um: np.ndarray, hi_um: np.ndarray, logg: float) -> np.ndarray:
    """Return ln of the band-mean stellar flux, [nT, nbin], on each bin's own edges (bins may overlap or gap)."""
    cols = [stellar.band_log_flux(grid, 1.0e4 / np.array([lo, hi]), logg)[:, 0] for lo, hi in zip(lo_um, hi_um)]
    return np.stack(cols, axis=1)


def contamination(obs: dict, log_s: np.ndarray, grid: stellar.StellarGrid, f, t_spot: float, t_phot: float):
    """Return the depth the spots add per bin, D (1 - 1/eps), and what is left after a weighted mean per group.

    ``f`` is one covering fraction, or a dict of one per group (visits at different rotation phases).
    """
    f_bin = np.array([f[g] for g in obs["group"]]) if isinstance(f, dict) else f
    eps = np.asarray(stellar.tls_factor(f_bin, t_spot, t_phot, grid.teff_k, log_s), float)
    if not np.all(np.isfinite(eps)):
        raise ValueError(f"T_spot {t_spot} K or T_phot {t_phot} K is outside the stellar grid")
    added = obs["depth"] * (1.0 - 1.0 / eps)
    weight = 1.0 / obs["sigma"] ** 2
    left = np.empty_like(added)
    for g in obs["groups"]:
        m = obs["group"] == g
        left[m] = added[m] - np.sum(weight[m] * added[m]) / np.sum(weight[m])
    return added, left


def band_mean(obs: dict, left: np.ndarray, band_um: tuple[float, float]) -> tuple[float, float, float, int]:
    """Return (mean residual, error of the band mean, median bin error) in ppm, and the bin count, in a band."""
    m = (obs["wl"] >= band_um[0]) & (obs["wl"] <= band_um[1])
    if not m.any():
        return float("nan"), float("nan"), float("nan"), 0
    weight = 1.0 / obs["sigma"][m] ** 2
    mean = np.sum(weight * left[m]) / np.sum(weight)
    return PPM * mean, PPM / np.sqrt(np.sum(weight)), PPM * np.median(obs["sigma"][m]), int(m.sum())


def main() -> None:
    """Measure the residual of each host's spot cases on the real bins and write tls_residual.csv."""
    grid = stellar.load_grid(stellar.grid_path())
    rows = []
    for planet, host in HOSTS.items():
        cfg = run_setup.load_spec(SPEC_DIR / f"{host.spec}_all.yaml").cfg
        obs = observations.load_real_observations(cfg)
        log_s = bin_log_flux(grid, obs["wl_lo"], obs["wl_hi"], host.logg)
        t_rackham = rackham_spot_temperature(host.teff_k)
        zero, zero_left = contamination(obs, log_s, grid, 0.0, t_rackham, host.teff_k)
        if np.any(zero != 0.0) or np.any(zero_left != 0.0):
            raise RuntimeError(f"{planet}: f = 0 does not give zero contamination")
        cases = [
            ("Rackham+2019 spots, mean", host.f_spot, t_rackham, None),
            ("2x Rackham mean", 2.0 * host.f_spot, t_rackham, None),
            ("Rackham +1 sigma upper", host.f_spot_upper, t_rackham, None),
            *PAPER_CASES.get(planet, []),
        ]
        n = obs["wl"].size
        counts = {g: int(np.sum(obs["group"] == g)) for g in obs["groups"]}
        print(f"\n{planet}  {host.sptype}  Teff {host.teff_k:.0f} K  log g {host.logg}  bins {n} {counts}")
        for label, f, t_spot, t_phot in cases:
            t_phot = host.teff_k if t_phot is None else t_phot
            added, left = contamination(obs, log_s, grid, f, t_spot, t_phot)
            f = max(f.values()) if isinstance(f, dict) else f  # the table lists the larger fraction
            z = left / obs["sigma"]
            chi2 = float(np.sum(z**2))
            per_group = {g: float(np.sum(z[obs["group"] == g] ** 2)) for g in obs["groups"]}
            h2s = band_mean(obs, left, H2S_BAND_UM)
            so2 = band_mean(obs, left, SO2_BAND_UM)
            flanks = [band_mean(obs, left, b)[0] for b in SO2_FLANKS_UM]
            so2_contrast = so2[0] - 0.5 * (flanks[0] + flanks[1])
            print(
                f"  {label:52s} f {100 * f:5.2f}%  T_spot {t_spot:5.0f} K  mean added {PPM * added.mean():7.1f} ppm"
                f"  chi2 {chi2:7.2f} / {n}  max|z| {np.abs(z).max():4.2f}"
                f"  H2S {h2s[0]:6.1f} (+-{h2s[1]:.0f}, bin {h2s[2]:.0f}, n {h2s[3]})"
                f"  SO2 {so2[0]:6.1f} (+-{so2[1]:.0f}, bin {so2[2]:.0f}, n {so2[3]}) vs flanks {so2_contrast:5.2f}"
                f"  by group { ({g: round(c, 2) for g, c in per_group.items()}) }"
            )
            if planet == "HD 189733b":  # where in wavelength the chi-square sits
                for lo in np.arange(2.4, 5.0, 0.4):
                    m = (obs["wl"] >= lo) & (obs["wl"] < lo + 0.4)
                    parts = {g: round(float(np.sum(z[m & (obs["group"] == g)] ** 2)), 1) for g in obs["groups"]}
                    print(f"      {lo:.1f}-{lo + 0.4:.1f} um: chi2 {parts}, mean left {PPM * left[m].mean():6.1f} ppm")
            rows.append(
                {
                    "planet": planet,
                    "host_sptype": host.sptype,
                    "teff_k": host.teff_k,
                    "logg_cgs": host.logg,
                    "case": label,
                    "f_spot_percent": round(100 * f, 3),
                    "t_spot_k": round(t_spot),
                    "n_bins": n,
                    "mean_added_ppm": round(PPM * float(added.mean()), 2),
                    "chi2_after_group_constants": round(chi2, 3),
                    "max_abs_residual_sigma": round(float(np.abs(z).max()), 3),
                    "h2s_3p7_4p0_residual_ppm": round(h2s[0], 2),
                    "h2s_band_mean_error_ppm": round(h2s[1], 1),
                    "h2s_median_bin_error_ppm": round(h2s[2], 1),
                    "so2_4p0_4p1_residual_ppm": round(so2[0], 2),
                    "so2_band_mean_error_ppm": round(so2[1], 1),
                    "so2_median_bin_error_ppm": round(so2[2], 1),
                    "so2_minus_flanks_ppm": round(so2_contrast, 2),
                }
            )
    with OUT.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
