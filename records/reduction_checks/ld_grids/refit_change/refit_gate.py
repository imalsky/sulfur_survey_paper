"""Compare the change of one visit's science spectrum with what the new orbit and limb darkening predict.

usage: refit_gate.py TARGET_DIR SUPERSEDED_NAME DET PERIOD_D

Per science bin a noiseless batman curve is made with the earlier orbit, coefficients and fitted Rp/R*, on the
visit's own times, and fitted for Rp/R* with the new orbit and coefficients. Printed: the predicted and measured
change of the depth, and their difference against the bin error. A change the prediction does not explain did
not come from the orbit or the coefficients.
"""

import glob
import json
import sys

import batman
import h5py
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

PPM = 1e6
RP_SEARCH = (0.5, 1.5)  # bounds of the fitted Rp/R*, as factors of the earlier value
RP_XATOL = 1e-9  # tolerance of the fitted Rp/R*; 1e-9 is under 0.001 ppm in depth


def load(root: str, det: str) -> tuple[np.ndarray, np.ndarray, dict, pd.DataFrame]:
    """Return times, quadratic coefficients per bin, the detector's orbit and the science spectrum of one run."""
    (lc,) = glob.glob(f"{root}/{det}/Stage4_sci/S4_*/ap*/S4_*_LCData.h5")
    with h5py.File(lc) as h:
        time, ld = h["time"][:], h["exotic-ld_quad"][:]
    with open(f"{root}/orbit.json") as f:
        orbit = json.load(f)["detectors"][det]
    (spec,) = glob.glob(f"{root}/spectrum/*_{det.upper()}_R100.csv")
    return time, ld, orbit, pd.read_csv(spec)


def curve(time: np.ndarray, orbit: dict, period: float, rp: float, u: np.ndarray) -> np.ndarray:
    """Return the circular-orbit batman light curve for Rp/R* `rp` and quadratic coefficients `u`."""
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc = orbit["t0_bmjd"] - orbit["time_offset"], period, rp, orbit["a_rs"], orbit["inc"]
    p.ecc, p.w, p.u, p.limb_dark = 0.0, 90.0, list(u), "quadratic"
    return batman.TransitModel(p, time).light_curve(p)


def main() -> None:
    """Print the per-bin table and the summary line."""
    top, old_name, det, period = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    t_old, ld_old, orb_old, s_old = load(f"{top}/{old_name}", det)
    t_new, ld_new, orb_new, s_new = load(top, det)
    if not (np.array_equal(t_old, t_new) and np.allclose(s_old["wave_low"], s_new["wave_low"])):
        raise ValueError(f"{top} {det}: the two runs differ in times or bins; the gate needs the same light curves")
    mid = orb_new["t0_bmjd"] - orb_new["time_offset"]
    time = t_new - (0.0 if abs(np.median(t_new) - mid) < 1 else orb_new["time_offset"])
    print(
        f"orbit: a/R* {orb_old['a_rs']:.4f} -> {orb_new['a_rs']:.4f}, inc {orb_old['inc']:.4f} -> "
        f"{orb_new['inc']:.4f}, white Rp/R* {orb_old['rp']:.6f} -> {orb_new['rp']:.6f}"
    )
    rows = []
    for i in range(len(s_new)):
        rp0 = s_old["rp/rs"][i]
        y = curve(time, orb_old, period, rp0, ld_old[i])
        u_new = ld_new[i]
        fit = minimize_scalar(
            lambda r, y=y, u=u_new: np.sum((curve(time, orb_new, period, r, u) - y) ** 2),
            bounds=(RP_SEARCH[0] * rp0, RP_SEARCH[1] * rp0),
            method="bounded",
            options={"xatol": RP_XATOL},
        )
        rp1 = s_new["rp/rs"][i]
        pred, meas = (fit.x**2 - rp0**2) * PPM, (rp1**2 - rp0**2) * PPM
        err = 2 * rp1 * 0.5 * (s_new["rp/rs_err_low"][i] + s_new["rp/rs_err_hih"][i]) * PPM
        rows.append((s_new["wave"][i], u_new[0] - ld_old[i][0], u_new[1] - ld_old[i][1], pred, meas, meas - pred, err))
    r = np.array(rows)
    for w, du1, du2, pred, meas, d, err in r:
        print(
            f"{w:.3f} um  du1 {du1:+.4f} du2 {du2:+.4f}  predicted {pred:+6.1f}  measured {meas:+6.1f}  "
            f"diff {d:+6.1f} ppm  ({d / err:+.2f} of the bin error {err:.0f})"
        )
    wave, pred, meas, diff = r[:, 0], r[:, 3], r[:, 4], r[:, 5]
    print(
        f"predicted mean {pred.mean():+.1f} ppm, measured mean {meas.mean():+.1f} ppm; measured minus predicted: "
        f"mean {diff.mean():+.2f}, rms {diff.std():.2f}, largest {np.abs(diff).max():.1f} ppm, largest in bin "
        f"errors {np.abs(diff / r[:, 6]).max():.2f}; slope predicted {np.polyfit(wave, pred, 1)[0]:+.2f}, measured "
        f"{np.polyfit(wave, meas, 1)[0]:+.2f}, unpredicted {np.polyfit(wave, diff, 1)[0]:+.2f} ppm/um"
    )


if __name__ == "__main__":
    main()
