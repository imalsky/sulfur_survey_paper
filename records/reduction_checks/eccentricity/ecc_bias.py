"""Bias of a circular transit fit on an eccentric transit.

For each published eccentric solution: make a noise-free batman transit with that e and omega and the
catalogue a/R*, inclination and Rp/R* (records/planet_parameters/reduction_params.csv), then fit it with a
circular model (mid-time, a/R*, inclination, Rp/R* free; limb darkening fixed, as in our white-light fit).
Then hold the fitted circular geometry and fit Rp/R* alone on the same eccentric transit made with the
limb darkening of the visit's most limb-darkened spectral bin, as our spectral fits do.

omega follows batman (and the radial-velocity convention): omega = 90 deg puts periastron at transit.
Each case is run at its quoted omega and over an omega scan (0-330 deg, step 30), since omega is poorly
known (HAT-P-26b) or precesses (TOI-1130b).

usage: python -E -s ecc_bias.py PAPER_DIR OUT_CSV   (Eureka! environment: batman, scipy, h5py)
PAPER_DIR is the sulfur_survey_paper folder.
"""

import csv
import glob
import os
import sys

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

PARAMS = "records/planet_parameters/reduction_params.csv"
LCDATA = "data/inhouse_reductions/{}/{}/Stage4_sci/*/*/*LCData.h5"
OMEGA_SCAN = np.arange(0.0, 360.0, 30.0)

# (planet, label, e, omega_deg, source). Values as given in the NASA Exoplanet Archive "ps" rows or in the
# papers (see notes.md). Where a paper gives no omega, 90 deg is entered and the omega scan stands in.
CASES = [
    ("HAT-P-26 b", "null test", 0.0, 90.0, "e = 0: the fit must return the truth"),
    ("HAT-P-26 b", "Hartman11", 0.124, 54.0, "Hartman et al. 2011 Table 5, adopted solution"),
    ("HAT-P-26 b", "Knutson14", 0.14, 46.0, "Knutson et al. 2014, Archive row"),
    ("HAT-P-26 b", "95% limit", 0.22, 90.0, "Hartman et al. 2011 sec. 4.3, 95% upper limit"),
    ("TOI-1130 b", "Borsato24", 0.052162, 141.11, "Borsato et al. 2024 Table 5 (fixed by Barat et al. 2026)"),
    ("TOI-1130 b", "Korth23", 0.0541, 144.24, "Korth et al. 2023 Table 3"),
    ("HD 189733 b", "Rosenthal21", 0.027, 20.0, "Rosenthal et al. 2021, Archive row"),
    ("HD 189733 b", "Paredes21", 0.028, 136.42, "Paredes et al. 2021, Archive row"),
    ("HD 209458 b", "Rosenthal21", 0.010, 0.0, "Rosenthal et al. 2021, Archive row"),
    (
        "HD 209458 b",
        "Maguire26",
        0.0112,
        62.1,
        "Maguire et al. 2026 (maguire26_hd209.txt 374-379), eccentric test fit, not adopted",
    ),
    (
        "HD 209458 b",
        "Maguire26+3s",
        0.0196,
        62.1,
        "Maguire et al. 2026 (maguire26_hd209.txt 383-386), their e + 3 sigma test",
    ),
    ("HAT-P-12 b", "Knutson14", 0.026, 97.0, "Knutson et al. 2014, Archive row"),
    ("WASP-15 b", "Knutson14", 0.038, 240.0, "Knutson et al. 2014, Archive row"),
    ("HAT-P-30 b", "Johnson11", 0.035, 252.0, "Johnson et al. 2011, Archive row (tested by Claringbold et al. 2026)"),
    ("HAT-P-30 b", "Knutson14", 0.020, 114.0, "Knutson et al. 2014, Archive row"),
    ("WASP-80 b", "Triaud15", 0.002, 94.0, "Triaud et al. 2015, Archive row"),
    (
        "WASP-166 b",
        "Hellier19",
        0.03,
        90.0,
        "Hellier et al. 2019 (hellier19_wasp166.txt 488-494), free fit, not adopted; no omega",
    ),
    (
        "NGTS-2 b",
        "Raynard18",
        0.035,
        90.0,
        "Raynard et al. 2018 (raynard18_ngts2.txt 1013-1032), free fit, not adopted; no omega",
    ),
    ("HAT-P-11 b", "Yee18", 0.218, 19.0, "Yee et al. 2018, omega of the star; the planet's is 199 (arXiv:2612.27513 Table 1)"),
]

# Planets with no in-house reduction yet borrow the limb darkening of the reduced host nearest in Teff
# (HD 189733 5052 K -> HAT-P-26 5079 K; HD 209458 6091 K -> HAT-P-30 6304 K; WASP-80 4143 K -> TOI-1130
# 4360 K; NGTS-2 6478 K -> HAT-P-30 6304 K; HAT-P-11 4653 K -> TOI-1130
# 4360 K), with a 60 s cadence and a window of three transit durations.
PROXY = {"HD 189733 b": "HAT-P-26 b", "HD 209458 b": "HAT-P-30 b", "WASP-80 b": "TOI-1130 b", "NGTS-2 b": "HAT-P-30 b",
         "HAT-P-11 b": "TOI-1130 b"}  # fmt: skip
PROXY_CADENCE_S = 60.0


def visit(planet):
    """White-light LD (NRS2, or the only detector), most limb-darkened bin LD, cadence (d), span (d)."""
    folder = planet.replace(" ", "")
    files = {det: sorted(glob.glob(LCDATA.format(folder, det))) for det in ("nrs1", "nrs2")}
    files = {det: f[0] for det, f in files.items() if f}
    if not files:
        raise FileNotFoundError(f"no Stage 4 LCData for {planet}; add it to PROXY")
    white_det = "nrs2" if "nrs2" in files else "nrs1"
    edge, white = None, None
    for det, path in files.items():
        with h5py.File(path, "r") as h:
            quad = h["exotic-ld_quad"][:]
            if det == white_det:
                white = h["exotic-ld_quad_white"][0]
                t = h["time"][:]
            k = int(np.argmax(quad[:, 0]))
            if edge is None or quad[k, 0] > edge[0]:
                edge = quad[k]
    return white, edge, float(np.median(np.diff(t))), float(t[-1] - t[0]), white_det


def model(t, t0, per, rp, a, inc, ecc, w, u, cadence):
    """Quadratic-law batman light curve, supersampled over the exposure (times and cadence in days)."""
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = t0, per, rp, a, inc, ecc, w, list(u), "quadratic"
    m = batman.TransitModel(p, t, supersample_factor=5, exp_time=cadence)
    return m.light_curve(p)


def fit_case(row, ecc, w, white, edge, cadence, span):
    """Fit a circular model to one eccentric transit; return the biases of the depth and the geometry."""
    per, a0, inc0, rp0 = row["per"], row["a"], row["inc"], row["rp"]
    t = np.arange(-span / 2, span / 2, cadence)
    data = model(t, 0.0, per, rp0, a0, inc0, ecc, w, white, cadence)

    def resid(x):
        return 1e6 * (model(t, x[0], per, x[3], x[1], x[2], 0.0, 90.0, white, cadence) - data)

    x0 = [0.0, a0, min(inc0, 89.999), rp0]
    lo = [-0.02, 0.5 * a0, 75.0, 0.5 * rp0]
    hi = [0.02, 1.5 * a0, 90.0, 1.5 * rp0]
    sol = least_squares(resid, x0, bounds=(lo, hi), x_scale=[1e-3, 0.1, 0.1, 1e-3], xtol=1e-14, ftol=1e-14, gtol=1e-14)
    t0f, af, incf, rpf = sol.x
    data_edge = model(t, 0.0, per, rp0, a0, inc0, ecc, w, edge, cadence)
    sol_e = least_squares(
        lambda x: 1e6 * (model(t, t0f, per, x[0], af, incf, 0.0, 90.0, edge, cadence) - data_edge),
        [rpf],
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    )
    rpe = sol_e.x[0]
    return {
        "d_depth_white_ppm": 1e6 * (rpf**2 - rp0**2),
        "d_depth_edge_ppm": 1e6 * (rpe**2 - rp0**2),
        "d_aRs": af - a0,
        "d_aRs_frac": af / a0 - 1.0,
        "d_inc_deg": incf - inc0,
        "d_t0_s": 86400.0 * t0f,
        "rms_resid_ppm": float(np.sqrt(np.mean(sol.fun**2))),
        "expected_aRs_frac": (1 + ecc * np.sin(np.radians(w))) / np.sqrt(1 - ecc**2) - 1.0,
    }


def main(paper, out_csv):
    """Run every case and its omega scan from the paper folder; print one line per case and write the table."""
    os.chdir(paper)
    with open(PARAMS) as fh:
        cat = {r["pl_name"]: r for r in csv.DictReader(fh)}
    rows = []
    for planet, label, ecc, w, source in CASES:
        c = cat[planet]
        row = {
            "per": float(c["pl_orbper"]),
            "a": float(c["pl_ratdor"]),
            "inc": float(c["pl_orbincl"]),
            "rp": float(c["pl_ratror"]),
        }
        if planet in PROXY:
            white, edge, _, _, det = visit(PROXY[planet])
            cadence, span, ld_from = PROXY_CADENCE_S / 86400.0, 3 * float(c["pl_trandur"]) / 24.0, PROXY[planet]
        else:
            white, edge, cadence, span, det = visit(planet)
            ld_from = planet
        quoted = fit_case(row, ecc, w, white, edge, cadence, span)
        scan = [fit_case(row, ecc, ws, white, edge, cadence, span) for ws in OMEGA_SCAN] if ecc > 0 else [quoted]
        worst = max(scan, key=lambda r: abs(r["d_depth_white_ppm"]))
        worst_edge = max(abs(r["d_depth_edge_ppm"] - r["d_depth_white_ppm"]) for r in scan)
        out = {
            "planet": planet,
            "case": label,
            "e": ecc,
            "omega_deg": w,
            "source": source,
            "aRs_cat": row["a"],
            "inc_cat": row["inc"],
            "rp_cat": row["rp"],
            "ld_from": f"{ld_from} {det}",
            "u_white": f"{white[0]:.4f} {white[1]:.4f}",
            "u_edge": f"{edge[0]:.4f} {edge[1]:.4f}",
            "cadence_s": round(cadence * 86400, 2),
            "span_h": round(span * 24, 2),
        }
        out.update({k: round(v, 4) for k, v in quoted.items()})
        out["d_depth_white_ppm_worst_omega"] = round(worst["d_depth_white_ppm"], 4)
        out["d_aRs_frac_worst_omega"] = round(max(abs(r["d_aRs_frac"]) for r in scan), 5)
        out["d_inc_deg_worst_omega"] = round(max(abs(r["d_inc_deg"]) for r in scan), 4)
        out["edge_minus_white_ppm_worst_omega"] = round(worst_edge, 4)
        rows.append(out)
        print(
            f"{planet:12s} {label:12s} e={ecc:<8g} w={w:<7g} dDepth={quoted['d_depth_white_ppm']:+8.3f} ppm "
            f"edge-white={quoted['d_depth_edge_ppm'] - quoted['d_depth_white_ppm']:+7.3f} ppm "
            f"da/R*={quoted['d_aRs']:+.4f} ({quoted['d_aRs_frac']:+.4%}, expected "
            f"{quoted['expected_aRs_frac']:+.4%}) di={quoted['d_inc_deg']:+.4f} deg "
            f"dt0={quoted['d_t0_s']:+.2f} s rms={quoted['rms_resid_ppm']:.3f} ppm | worst omega: "
            f"dDepth={out['d_depth_white_ppm_worst_omega']:+.3f} ppm, |edge-white|<="
            f"{out['edge_minus_white_ppm_worst_omega']:.3f} ppm | LD {out['u_white']} / {out['u_edge']} "
            f"({out['ld_from']}), cadence {out['cadence_s']} s, span {out['span_h']} h",
            flush=True,
        )
    with open(out_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
