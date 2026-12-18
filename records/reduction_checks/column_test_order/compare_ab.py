"""Compare the asis and premask Stage 4 light curves of one run and fit the channels that differ.

usage: compare_ab.py WORK TARGET DET VARIANT

WORK is the work folder given to ab_s4.py. Prints one block. The fit is least squares: rp, c0, c1 free, the
detector's white-light orbit from orbit.json, quadratic limb darkening from the run's LCData, as Stage 5's model.
"""

import csv
import glob
import json
import sys
import tomllib
from pathlib import Path

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

PAPER = Path(__file__).resolve().parents[3]


def load(pattern):
    """Read the arrays of the one LCData file matching PATTERN."""
    files = glob.glob(str(pattern))
    assert len(files) == 1, (pattern, files)
    with h5py.File(files[0]) as h:
        return {
            k: np.asarray(h[k][()])
            for k in (
                "time",
                "data",
                "err",
                "mask",
                "wave_low",
                "wave_hi",
                "flux_white",
                "err_white",
                "mask_white",
                "exotic-ld_quad",
                "exotic-ld_quad_white",
            )
        }


def fit(t, f, e, m, orb, period, u):
    """Fit rp, c0 and c1 of one light curve and return rp with its residual-scaled error."""
    good = (m == 0) & np.isfinite(f)
    t, f, e = t[good], f[good], e[good]
    p = batman.TransitParams()
    p.t0, p.per, p.a, p.inc, p.ecc, p.w = (
        orb["t0_bmjd"] - orb["time_offset"],
        period,
        orb["a_rs"],
        orb["inc"],
        0.0,
        90.0,
    )
    p.limb_dark, p.u, p.rp = "quadratic", list(u), orb["rp"]
    tt = t - orb["time_offset"]
    mod = batman.TransitModel(p, tt)
    tm = tt - np.median(tt)

    def resid(x):
        p.rp = x[0]
        return (f - mod.light_curve(p) * (x[1] + x[2] * tm)) / e

    r = least_squares(resid, [orb["rp"], np.median(f), 0.0], x_scale=[1e-3, 1e-3, 1e-3])
    cov = np.linalg.inv(r.jac.T @ r.jac) * np.mean(r.fun**2)  # errors scaled by the residual scatter
    return r.x[0], float(np.sqrt(cov[0, 0]))


def white_orbit(t, f, e, m, s, u):
    """Fallback when orbit.json is absent: fit t0, a/R*, inc, rp to the white light curve from targets.toml."""
    good = (m == 0) & np.isfinite(f)
    t, f, e = t[good], f[good] / np.median(f[good]), e[good] / np.median(f[good])
    off = float(np.floor(t.min()))
    n = np.round((np.median(t) - (s["t0_bjd"] - 2400000.5)) / s["period"])
    t0 = s["t0_bjd"] - 2400000.5 + n * s["period"] - off
    p = batman.TransitParams()
    p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u, p.rp = (
        t0,
        s["period"],
        s["a_rs"],
        s["inc"],
        0.0,
        90.0,
        "quadratic",
        list(u),
        s["rp_rs"],
    )
    tt = t - off
    mod = batman.TransitModel(p, tt)
    tm = tt - np.median(tt)

    def resid(x):
        p.t0, p.a, p.inc, p.rp = x[:4]
        return (f - mod.light_curve(p) * (x[4] + x[5] * tm)) / e

    r = least_squares(
        resid,
        [t0, s["a_rs"], s["inc"], s["rp_rs"], np.median(f), 0.0],
        bounds=([t0 - 0.1, 2, 70, 0.01, 0, -1], [t0 + 0.1, 50, 90, 0.5, 2, 1]),
    )
    return {"time_offset": off, "t0_bmjd": r.x[0] + off, "a_rs": r.x[1], "inc": r.x[2], "rp": r.x[3]}


def main(work, target, det, variant):
    """Print the white-light and per-channel changes between the asis and premask runs of one visit."""
    prod = load(PAPER / f"data/inhouse_reductions/{target}/{det}/Stage4_{variant}/S4_*/ap*/S4_*LCData.h5")
    a = load(Path(work) / f"runs/{target}/{det}/Stage4_{variant}_asis/S4_*/ap*/S4_*LCData.h5")
    b = load(Path(work) / f"runs/{target}/{det}/Stage4_{variant}_premask/S4_*/ap*/S4_*LCData.h5")
    repro = max(
        float(np.nanmax(np.abs(prod[k] - a[k]))) if prod[k].shape == a[k].shape else np.inf
        for k in ("data", "err", "mask", "flux_white")
    )
    toml = tomllib.loads((PAPER / "code/reduction_pipeline/targets.toml").read_text())
    period = toml[target]["period"]
    opath = PAPER / f"data/inhouse_reductions/{target}/orbit.json"
    if opath.exists():
        orb = json.loads(opath.read_text())["detectors"][det]
    else:
        orb = white_orbit(
            a["time"], a["flux_white"], a["err_white"], a["mask_white"], toml[target], a["exotic-ld_quad_white"][0]
        )
        print(f"no orbit.json: white-light lsq orbit {orb}")
    print(f"== {target} {det} {variant}: asis vs production max abs diff {repro:.3g}")
    wd = b["flux_white"] / np.nanmedian(b["flux_white"]) - a["flux_white"] / np.nanmedian(a["flux_white"])
    (rw_a, sw_a) = fit(
        a["time"], a["flux_white"], a["err_white"], a["mask_white"], orb, period, a["exotic-ld_quad_white"][0]
    )
    (rw_b, _) = fit(
        b["time"], b["flux_white"], b["err_white"], b["mask_white"], orb, period, b["exotic-ld_quad_white"][0]
    )
    sig_w = 0.5 * (orb["estimates"]["rp"]["err_lo"] + orb["estimates"]["rp"]["err_hi"]) if "estimates" in orb else sw_a
    print(
        f"white: rms change {np.nanstd(wd) * 1e6:.2f} ppm; depth change {(rw_b**2 - rw_a**2) * 1e6:+.2f} ppm "
        f"= {(rw_b - rw_a) / sig_w:+.3f} sigma (white rp error {sig_w:.2e})"
    )
    spec = sorted(
        glob.glob(str(PAPER / f"data/inhouse_reductions/{target}/spectrum/*{det.upper()}*.csv"))
        + glob.glob(str(PAPER / f"data/inhouse_reductions/{target}/spectrum/*.csv"))
    )
    rows = []
    for s in dict.fromkeys(spec):
        with open(s) as fh:
            rows += list(csv.DictReader(fh))
    for ch in range(a["data"].shape[0]):
        same = np.array_equal(a["data"][ch], b["data"][ch], equal_nan=True) and np.array_equal(
            a["mask"][ch], b["mask"][ch]
        )
        if same:
            continue
        ra, sa = fit(a["time"], a["data"][ch], a["err"][ch], a["mask"][ch], orb, period, a["exotic-ld_quad"][ch])
        rb, _ = fit(b["time"], b["data"][ch], b["err"][ch], b["mask"][ch], orb, period, b["exotic-ld_quad"][ch])
        lo, hi = a["wave_low"][ch], a["wave_hi"][ch]
        match = [r for r in rows if abs(float(r["wave_low"]) - lo) < 2e-4 and abs(float(r["wave_hig"]) - hi) < 2e-4]
        sig = 0.5 * (float(match[0]["rp/rs_err_low"]) + float(match[0]["rp/rs_err_hih"])) if match else sa
        src = "Stage 5" if match else "lsq, residual-scaled"
        dd = (rb**2 - ra**2) * 1e6
        print(
            f"ch {ch} {lo:.4f}-{hi:.4f} um: rp {ra:.6f} -> {rb:.6f}; depth change {dd:+.1f} ppm; bin rp error "
            f"{sig:.2e} ({src}; lsq {sa:.2e}) (depth error {2 * ra * sig * 1e6:.0f} ppm); "
            f"change {(rb - ra) / sig:+.3f} sigma; "
            f"masked points {int(a['mask'][ch].sum())} -> {int(b['mask'][ch].sum())}"
        )


if __name__ == "__main__":
    main(*sys.argv[1:5])
