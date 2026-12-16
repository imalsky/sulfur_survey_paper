"""Show where batman's step-size search fails for the record's white-light limb darkening, and why.

usage: batman_fac_check.py

batman picks the integration step factor fac by bisection between 5e-4 and 1 until the largest error of the model,
against the finest step, lies between 0.99 and 1 ppm (batman/transitmodel.py `_get_fac`); after 1000 steps it
raises "Convergence failure". This scans rp with the white-light 4-parameter coefficients of the record's Stage 4
file and prints, for each rp, whether batman raises and the error at the coarsest step (fac = 1). If that error is
under 0.99 ppm the target can never be reached and the search fails although every step is accurate enough.
"""

import batman
import numpy as np
from batman import _nonlinear_ld

U_WHITE = (0.499297814846737, -0.20167413070267187, 0.07785439265968189, -0.016598378670901644)  # white_record.log
FAC_LO = 5.0e-4  # batman's finest step factor
NPOINT = 1000  # batman's grid of separations for the search
RP_SCAN = (0.005, 0.0075, 0.01, 0.01017, 0.0125, 0.015, 0.02, 0.03, 0.05, 0.1, 0.1467)


def say(message: str) -> None:
    """Print one line."""
    print(message)  # noqa: T201


def coarse_error_ppm(rp: float) -> float:
    """Return batman's error measure at fac = 1 against fac = FAC_LO, ppm."""
    ds = np.linspace(0.0, 1.0 + rp, NPOINT)
    fine = _nonlinear_ld._nonlinear_ld(ds, rp, *U_WHITE, FAC_LO, 1)
    coarse = _nonlinear_ld._nonlinear_ld(ds, rp, *U_WHITE, 1.0, 1)
    return float(np.max(np.abs(coarse - fine)) * 1e6)


def raises(rp: float) -> bool:
    """Return whether batman.TransitModel raises for this rp (orbit of the record's white fit)."""
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.0, 4.0552765, rp, 11.3929, 87.7344, 0.0, 90.0
    p.limb_dark, p.u = "nonlinear", list(U_WHITE)
    try:
        batman.TransitModel(p, np.linspace(-0.15, 0.15, 100))
    except Exception as err:  # batman raises a bare Exception
        return "Convergence failure" in str(err)
    return False


def main() -> None:
    """Print the scan."""
    say(f"batman {batman.__version__}; white-light u = {U_WHITE}")
    say(f"{'rp':>8} {'raises':>6} {'error at fac=1 (ppm)':>21}")
    for rp in RP_SCAN:
        say(f"{rp:8.5f} {'yes' if raises(rp) else 'no':>6} {coarse_error_ppm(rp):21.4f}")


if __name__ == "__main__":
    main()
