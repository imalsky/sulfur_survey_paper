"""Size the parts of the HAT-P-12b SOSS order-1 slope against Heinke et al. 2026, with the replica's least-squares fit.

usage: python -E -s trace_fit.py STAGE3 LABEL OUT.csv --ld-data DIR [--spot] [--linear] [--our-ld] [--our-orbit]
       [--eureka-lc]

Run with the exoTEDRF baseline Python (batman, ExoTiC-LD); trace_fit.sh runs every variant and writes trace_fit.log.

The fit is records/reduction_checks/baseline_soss/replica/fit_lightcurves.py (the record's settings). Switches turn
one of our choices on: --spot masks the targets.toml spot window, --linear adds a free slope in time to the
baseline, --our-ld fixes u1, u2 at our Stage 4 (MPS-ATLAS) values, --our-orbit fixes t0, a/R*, inc at our orbit.json
per order. --eureka-lc fits Eureka!'s own pub light curves (data, err, mask) instead of the record's binning. Prints
the pass-bar statistics of each order (compare.py's group_bar arithmetic) against the published reference.
"""

import argparse
import csv
import glob
import json
import sys
from pathlib import Path

import numpy as np

P = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
sys.path.insert(0, str(P / "records/reduction_checks/baseline_soss/replica"))
import fit_lightcurves as F  # noqa: E402
from compare_lightcurves import light_curves, times  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

TOPDIR = P / "data/inhouse_reductions/HAT-P-12b_SOSS"
REF = {o: P / f"records/published_spectra/pass_bar_references/HAT-P-12b/SOSS_order{o}_Heinke.csv" for o in (1, 2)}
BAND = {1: (0.85, 2.81), 2: (0.63, 0.85)}
SPOT = (60115.464605, 60115.481271)
SPECTRACE = Path("/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_spectrace_0023.fits")


def lcdata(order: int) -> dict:
    """Our Stage 4 pub light curves and LD of one order."""
    import h5py

    f = glob.glob(str(TOPDIR / f"order{order}/Stage4_pub/*/*/S4_*_LCData.h5"))[0]
    with h5py.File(f, "r") as h:
        return {
            k: np.asarray(h[k][:]) for k in ("time", "data", "err", "mask", "wave_low", "wave_hi", "exotic-ld_quad")
        }


def bin_fit(t, f, e, geom, ld, linear):
    """p, its error with the record's jitter rule; geometry and LD fixed; optional linear baseline."""
    jit = 0.0
    tm = t - t.mean()

    def model(x):
        base = (1 + x[2] * tm) if linear else 1.0
        return F.transit(t, *geom, x[0], *ld) * base / (1 + x[1])

    def resid(x):
        return np.append((f - model(x)) / np.hypot(e, jit), x[1] / F.MFLUX_SIGMA)

    x0 = [F.START["p"], 0.0, 0.0] if linear else [F.START["p"], 0.0]
    lo = [F.P_BOUNDS[0], -np.inf, -np.inf][: len(x0)]
    hi = [F.P_BOUNDS[1], np.inf, np.inf][: len(x0)]
    fit = least_squares(resid, x0, bounds=(lo, hi), x_scale="jac")
    r = f - model(fit.x)
    jit = float(np.clip(np.sqrt(max(np.var(r) - np.mean(e**2), 0.0)), *np.array(F.JITTER_PPM) * F.PPM))
    fit = least_squares(resid, fit.x, bounds=(lo, hi), x_scale="jac")
    err = np.sqrt(np.diag(np.linalg.inv(fit.jac.T @ fit.jac)))
    return float(fit.x[0]), float(err[0])


def bar(lo, hi, depth, err, order):
    """compare.py group_bar arithmetic on the bins inside the band, matched to the reference by edges."""
    import pandas as pd

    pub = pd.read_csv(REF[order])
    keep = (lo >= BAND[order][0] - 1e-6) & (hi <= BAND[order][1] + 1e-6)
    d, e, w_lo, w_hi = depth[keep], err[keep], lo[keep], hi[keep]
    idx = [
        int(np.flatnonzero((np.abs(pub["wave_low"] - a) < 1e-5) & (np.abs(pub["wave_hig"] - b) < 1e-5))[0])
        for a, b in zip(w_lo, w_hi)
    ]
    rp = pub["rp/rs"].to_numpy()[idx]
    dp = rp**2
    ep = 2 * rp * 0.5 * (pub["rp/rs_err_low"].to_numpy()[idx] + pub["rp/rs_err_hih"].to_numpy()[idx])
    s = np.hypot(e, ep)
    off = np.sum((d - dp) / s**2) / np.sum(1 / s**2)
    diff = d - off - dp
    wave = 0.5 * (w_lo + w_hi)
    x = wave - wave.mean()
    coef, cov = np.polyfit(x, diff, 1, w=1 / s, cov="unscaled")
    chi2 = np.sum(((diff - np.polyval(coef, x)) / s) ** 2) / (len(x) - 2)
    return {
        "n": len(x),
        "offset_ppm": off * 1e6,
        "med_abs_sigma": float(np.median(np.abs(diff / s))),
        "frac_2sigma": float(np.mean(np.abs(diff / s) > 2)),
        "err_ratio": float(np.median(e / ep)),
        "slope_ppm_um": coef[0] * 1e6,
        "slope_over_scaled_err": abs(coef[0]) / np.sqrt(cov[0, 0] * chi2),
    }


def main():
    """Fit one variant and print the pass-bar statistics of each order."""
    ap = argparse.ArgumentParser()
    ap.add_argument("stage3", type=Path)
    ap.add_argument("label")
    ap.add_argument("out", type=Path)
    ap.add_argument("--ld-data", type=Path, required=True, help="ExoTiC-LD data folder holding stagger/")
    for k in ("--spot", "--linear", "--our-ld", "--our-orbit", "--eureka-lc"):
        ap.add_argument(k, action="store_true")
    a = ap.parse_args()
    orbit = json.loads((TOPDIR / "orbit.json").read_text()) if a.our_orbit else None
    lc, t_all = light_curves(a.stage3), times(a.stage3)
    base_mask = np.ones(t_all.size, dtype=bool)
    base_mask[0] = False
    if a.spot:
        base_mask &= np.logical_not((t_all >= SPOT[0]) & (t_all <= SPOT[1]))
    if not a.our_orbit:
        white = F.white_fit(
            t_all[base_mask], {o: (lc[o]["white"][base_mask], lc[o]["white_err"][base_mask]) for o in (1, 2)}
        )
    ldf = F.ld_coeffs(a.ld_data, SPECTRACE)
    rows = []
    for o in (1, 2):
        if a.our_orbit:
            d = orbit["detectors"][f"order{o}"]
            geom = (d["t0_bmjd"], d["a_rs"], d["a_rs"] * np.cos(np.radians(d["inc"])))
        else:
            geom = (white["t0"], white["a"], white["b"])
        ours = lcdata(o) if (a.our_ld or a.eureka_lc) else None
        if a.eureka_lc:
            t = ours["time"]
            m = np.ones(t.size, dtype=bool)
            m &= t - t[0] >= 87 / 86400  # the driver's start trim
            if a.spot:
                m &= np.logical_not((t >= SPOT[0]) & (t <= SPOT[1]))
            edges = list(zip(ours["wave_low"], ours["wave_hi"]))
            series = [(ours["data"][j], ours["err"][j], m & np.logical_not(ours["mask"][j])) for j in range(len(edges))]
        else:
            t = t_all
            edges = list(zip(lc[o]["wave_low"], lc[o]["wave_high"]))
            series = [(lc[o]["binned"][:, j], lc[o]["binned_err"][:, j], base_mask) for j in range(len(edges))]
        for j, ((lo, hi), (f, e, m)) in enumerate(zip(edges, series)):
            ld = ldf[o](lo, hi)
            if a.our_ld:
                k = np.flatnonzero((np.abs(ours["wave_low"] - lo) < 1e-5) & (np.abs(ours["wave_hi"] - hi) < 1e-5))
                if k.size == 1:
                    ld = tuple(ours["exotic-ld_quad"][k[0]])
            p, dp = bin_fit(t[m], f[m], e[m], geom, ld, a.linear)
            rows.append({"order": o, "lo": lo, "hi": hi, "depth": p**2, "err": 2 * p * dp})
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for o in (1, 2):
        r = [x for x in rows if x["order"] == o]
        b = bar(*(np.array([x[k] for x in r]) for k in ("lo", "hi", "depth", "err")), o)
        print(
            a.label,
            f"order{o}",
            " ".join(f"{k}={v:.3g}" if isinstance(v, float) else f"{k}={v}" for k, v in b.items()),
            flush=True,
        )


if __name__ == "__main__":
    main()
