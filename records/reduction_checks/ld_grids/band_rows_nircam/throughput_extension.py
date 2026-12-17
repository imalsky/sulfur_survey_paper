"""Check that Eureka! 1.4's always-on throughput extension leaves coefficients unchanged inside the shipped range.

usage: throughput_extension.py LD_DIR

Eureka! 1.4 `generate_LD.py` compares band edges in angstroms with the throughput edge in um, so it always extends
the G395H throughput to the blue and the F444W throughput to the red and passes the result as a custom
throughput. This prints quadratic coefficients of bands inside the shipped range from the shipped mode and from
the extended custom throughput (built as in Eureka!), for one Stagger star.
"""

import sys

import numpy as np
from exotic_ld import StellarLimbDarkening

MU_MIN = 0.1
STAR = (0.0, 5500, 4.5)  # [M/H], Teff (K), log g of a Stagger node


def extended(mode: str, wave: np.ndarray, thr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return the throughput as Eureka! 1.4 extends it (generate_LD.py, the two extrapolation branches)."""
    if mode == "JWST_NIRCam_F444":
        use = wave > 42000
        poly = np.polyfit(wave[use], thr[use], deg=7)
        new = np.linspace(wave[-1], 50450, 1000)
        return np.append(wave, new), np.append(thr, np.clip(np.polyval(poly, new), 0, None))
    use = np.logical_or(wave > 32000, wave < 30000)
    poly = np.polyfit(wave[use], thr[use], deg=7)
    new = np.linspace(2.733e4, wave[0], 10000)
    return np.append(new, wave), np.append(np.clip(np.polyval(poly, new) - 0.015, 0, None), thr)


def main() -> None:
    """Print the coefficients both ways for a few bands of each mode."""
    star = StellarLimbDarkening(*STAR, "stagger", sys.argv[1])
    for mode, bands in (
        ("JWST_NIRSpec_G395H", ((2.95, 2.97), (3.50, 3.54), (4.00, 4.04), (5.00, 5.05))),
        ("JWST_NIRCam_F444", ((3.95, 3.99), (4.40, 4.45), (4.90, 4.95))),
    ):
        wave, thr = star._read_sensitivity_data(mode)
        cw, ct = extended(mode, wave, thr)
        sys.stdout.write(
            f"{mode}: shipped range {wave[0] / 1e4:.4f}-{wave[-1] / 1e4:.4f} um, extended "
            f"{cw[0] / 1e4:.4f}-{cw[-1] / 1e4:.4f} um\n"
        )
        for lo, hi in bands:
            rng = [lo * 1e4, hi * 1e4]
            a = np.array(star.compute_quadratic_ld_coeffs(rng, mode, mu_min=MU_MIN))
            b = np.array(star.compute_quadratic_ld_coeffs(rng, "custom", cw, ct, mu_min=MU_MIN))
            sys.stdout.write(
                f"  {lo:.2f}-{hi:.2f} um  shipped {a}  extended {b}  max |difference| {np.abs(a - b).max():.2e}\n"
            )


if __name__ == "__main__":
    main()
