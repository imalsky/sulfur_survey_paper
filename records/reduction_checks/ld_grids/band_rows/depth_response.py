"""Print how far a fitted transit depth moves when the fixed quadratic limb darkening is wrong by a given amount.

usage: depth_response.py

A noiseless batman light curve is made with (U1, U2) and fitted for Rp/R* alone, the orbit fixed as in the driver's
channel fits, with the coefficients held at (U1 + du1, U2 + du2).
"""

import batman
import numpy as np
from scipy.optimize import minimize_scalar

U = (0.07, 0.14)  # typical quadratic coefficients of the hosts at 4 um
HALF_WINDOW_D = 0.12  # days each side of mid-transit
N_POINTS = 2000
# name, Rp/R*, a/R*, inclination (deg), period (d): the driver's white-light orbits, rounded
SYSTEMS = (
    ("WASP-166b", 0.0539, 11.43, 88.18, 5.4435),
    ("WASP-39b", 0.1457, 11.39, 87.75, 4.0553),
    ("HAT-P-26b", 0.0715, 12.0, 87.3, 4.2345),
    ("HAT-P-30b", 0.1102, 6.808, 82.728, 2.8106),  # impact parameter 0.86
)
# the last shift is HAT-P-30b's 3.27-3.30 um band (one model row): as written minus resampled
SHIFTS = ((0.001, 0.0), (0.0, 0.001), (0.004, 0.002), (0.006, 0.006), (-0.00394, -0.00401))


def response(rp: float, a: float, inc: float, per: float, du: tuple[float, float]) -> float:
    """Return the change of the fitted depth in ppm."""
    t = np.linspace(-HALF_WINDOW_D, HALF_WINDOW_D, N_POINTS)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.0, per, rp, a, inc, 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(U)
    truth = batman.TransitModel(p, t).light_curve(p)

    def chi2(r: float) -> float:
        p.rp, p.u = r, [U[0] + du[0], U[1] + du[1]]
        return float(np.sum((batman.TransitModel(p, t).light_curve(p) - truth) ** 2))

    fit = minimize_scalar(chi2, bounds=(0.9 * rp, 1.1 * rp), method="bounded", options={"xatol": 1e-9}).x
    return (fit**2 - rp**2) * 1e6


def main() -> None:
    """Print the depth change of each system for each coefficient shift."""
    for name, rp, a, inc, per in SYSTEMS:
        for du in SHIFTS:
            shift = response(rp, a, inc, per, du)
            print(f"{name}: du1 {du[0]} du2 {du[1]} -> depth {shift:+.2f} ppm of {rp**2 * 1e6:.0f}")


if __name__ == "__main__":
    main()
