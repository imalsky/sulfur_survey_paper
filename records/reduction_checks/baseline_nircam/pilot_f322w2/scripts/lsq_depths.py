"""Depths of the 49 R = 100 F322W2 channels by one least-squares recipe, against the record's fixed-LD spectrum.

usage: lsq_depths.py PILOT_DIR OUT_CSV LABEL=LCDATA_H5[:TRIM_MIN[:LD_CSV]] [...]
  PILOT_DIR  the pilot work folder (it holds record/, the record's Zenodo files)
  LCDATA_H5  a Stage 4 light-curve file (the record's or ours); "record" names the record's own file
  TRIM_MIN   minutes removed from the start of the visit (default 0, as the record)
  LD_CSV     a two-column table of quadratic coefficients per channel (default: the file's own exotic-ld_quad)

The recipe is the one Carter et al. 2024 describe for these light curves (methods, "Spectrophotometric Light Curve
Fitting"; Table 1): a batman transit with the orbit held at the joint white-light values, quadratic limb darkening
held, times a line in time; free: Rp/R*, the line's two terms. Masked points are left out. The same recipe on every
set of light curves leaves only the light curves (or the one named setting) as the cause of a depth difference.
Writes one row per channel and label to OUT_CSV and prints the comparison with the record's table.
"""

import csv
import pathlib
import sys

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

ZEN = pathlib.Path("record") / "ZENODO"  # in PILOT_DIR
RECORD_LC = ZEN / "3_SPECTROSCOPIC_LIGHT_CURVES" / "NIRCam_F322W2" / "R100" / "S4_wasp39b_ap0_bg0_LCData.h5"
RECORD_TABLE = ZEN / "4_TRANSMISSION_SPECTRA" / "Fixed_LimbDarkening" / "NIRCam_F322W2" / "R100.csv"
PERIOD = 4.0552842  # days, Carter et al. 2024 Table 1
A_RS, INC = 11.390, 87.7369  # Table 1
T0 = 2459783.5015000 - 2400000.5  # Table 1, NIRCam mid-transit, as BMJD_TDB (the files' time axis)
PPM = 1e6


def say(text: str) -> None:
    """Print one line."""
    sys.stdout.write(text + "\n")


def fit_depths(time: np.ndarray, flux: np.ndarray, mask: np.ndarray, limb: np.ndarray, trim_min: float):
    """Return depth and its least-squares error for every channel."""
    keep_t = time >= time[0] + trim_min / 1440.0
    out = []
    for lc, bad, (u1, u2) in zip(flux, mask, limb, strict=True):
        ok = keep_t & ~bad & np.isfinite(lc)
        t, y = time[ok], lc[ok] / np.median(lc[ok])
        q = batman.TransitParams()
        q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.limb_dark, q.u, q.rp = (
            T0,
            PERIOD,
            A_RS,
            INC,
            0.0,
            90.0,
            "quadratic",
            [
                u1,
                u2,
            ],
            0.146,
        )
        model = batman.TransitModel(q, t)

        def resid(p, q=q, model=model, t=t, y=y):
            q.rp = p[0]
            return model.light_curve(q) * (p[1] + p[2] * (t - t.mean())) - y

        fit = least_squares(resid, [0.146, 1.0, 0.0], x_scale=[1e-3, 1e-3, 1e-3])
        jac = fit.jac
        cov = np.linalg.inv(jac.T @ jac) * np.sum(fit.fun**2) / (t.size - 3)
        rp, srp = fit.x[0], np.sqrt(cov[0, 0])
        out.append((rp**2, 2 * rp * srp, ok.sum()))
    return np.array(out)


def load(pilot: pathlib.Path, spec: str):
    """Read time, flux, mask, LD coefficients, trim and bin centres of one LABEL=... argument."""
    label, rest = spec.split("=", 1)
    parts = rest.split(":")
    path = pilot / RECORD_LC if parts[0] == "record" else pathlib.Path(parts[0])
    trim = float(parts[1]) if len(parts) > 1 and parts[1] else 0.0
    with h5py.File(path) as f:
        time, flux = f["time"][()].astype(np.float64), f["data"][()].astype(np.float64)  # native byte order for batman
        mask = f["mask"][()].astype(bool)
        limb = f["exotic-ld_quad"][()]
        centre = f["wave_mid"][()]
    if len(parts) > 2:
        limb = np.loadtxt(parts[2], delimiter=",", usecols=(0, 1))
    return label, time, flux, mask, limb, trim, centre


def main() -> None:
    """Fit every named set of light curves and compare with the record's table."""
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    pilot = pathlib.Path(sys.argv[1])
    with (pilot / RECORD_TABLE).open() as fh:
        table = list(csv.DictReader(fh))
    rp = np.array([float(r["rp/rs"]) for r in table])
    err = 0.5 * np.array([float(r["rp/rs_err_low"]) + float(r["rp/rs_err_hih"]) for r in table])
    pub, pub_err = rp**2, 2 * rp * err
    say(f"record table: 49 bins, median depth error {np.median(pub_err) * PPM:.1f} ppm")
    say(f"{'label':16s} minus record table: mean ppm  rms ppm  median|d|/err  max|d|/err  (bin of max)  lsq err ppm")
    rows = []
    for spec in sys.argv[3:]:
        label, time, flux, mask, limb, trim, centre = load(pilot, spec)
        res = fit_depths(time, flux, mask, limb, trim)
        d = res[:, 0] - pub
        z = d / pub_err
        k = int(np.argmax(np.abs(z)))
        say(
            f"{label:16s} {d.mean() * PPM:31.1f} {d.std() * PPM:8.1f} {np.median(np.abs(z)):14.3f} "
            f"{np.abs(z).max():11.3f}  ({centre[k]:.3f} um)  {np.median(res[:, 1]) * PPM:10.1f}"
        )
        rows += [
            [label, f"{c:.6f}", f"{r[0]:.9e}", f"{r[1]:.6e}", int(r[2]), f"{p:.9e}", f"{e:.6e}"]
            for c, r, p, e in zip(centre, res, pub, pub_err, strict=True)
        ]
    with pathlib.Path(sys.argv[2]).open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["label", "wave_mid", "depth", "depth_err", "npoints", "record_depth", "record_err"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
