"""WASP-107b: which G395H NRS2 spectrum tilts against independent NIRCam F444W spectra (a different visit and
instrument) over their common band. Sing et al. 2024 NRS2 (pass-bar reference, their bins) and our NRS2
(production pub grid, same bins) are each averaged (inverse-variance) onto each F444W grid; the difference
(G395H minus F444W) is fitted with offset + slope, the slope error scaled by sqrt(reduced chi2).
F444W: Welbanks et al. 2024 Eureka!, Pegasus, tshirt (archive tables, BANDWIDTH half width) and ours (R100).

usage: w107_f444w.py   (writes logs/w107_f444w.log)
"""

import glob
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl  # noqa: E402

RAW = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/WASP-107b"
OURS_F444W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_F444W/spectrum/F444W_NRCALONG_R100.csv"
log = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/logs/w107_f444w.log", "w")


def say(*a):
    print(*a)
    print(*a, file=log, flush=True)


def ipac(path):
    lines = [ln for ln in open(path) if not ln.startswith("\\")]
    head = [h.strip() for h in lines[0].strip().strip("|").split("|")]
    rows = [ln.split() for ln in lines[4:] if ln.strip()]
    df = pd.DataFrame([r[: len(head)] for r in rows], columns=head[: len(rows[0])])
    return df


def archive_f444w(n):
    df = ipac(f"{RAW}/WASP_107_b_3.12045_5453_{n}.tbl")
    w = df.CENTRALWAVELNG.astype(float).to_numpy()
    hw = df.BANDWIDTH.astype(float).to_numpy()  # half width (manifest: inferred from the bin spacing)
    d = df.PL_TRANDEP.astype(float).to_numpy() * 1e4
    e = 0.5 * (df.PL_TRANDEPERR1.astype(float).abs() + df.PL_TRANDEPERR2.astype(float).abs()).to_numpy() * 1e4
    return w - hw, w + hw, d, e


def ours_f444w():
    z = pd.read_csv(OURS_F444W)
    rp = z["rp/rs"].to_numpy()
    return z.wave_low.to_numpy(), z.wave_hig.to_numpy(), rp**2 * 1e6, (2 * rp * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"])).to_numpy() * 1e6


prod = fl.production("nrs2")
dS, eS = fl.reference("nrs2", prod)
g395 = {"Sing NRS2": (dS, eS), "ours NRS2": (prod.d.to_numpy(), prod.e.to_numpy())}
gw = prod.wave.to_numpy()
f444 = {"Welbanks Eureka!": archive_f444w(3), "Welbanks Pegasus": archive_f444w(7), "Welbanks tshirt": archive_f444w(9),
        "ours F444W": ours_f444w()}
say("slope of (G395H NRS2 minus F444W), offset free, over the common band; ppm/um, error scaled by sqrt(chi2/dof)")
for fname, (lo, hi, dF, eF) in f444.items():
    say(f"-- {fname}: {len(lo)} bins {lo.min():.3f}-{hi.max():.3f} um, median width {np.median(hi - lo):.4f}")
    res = {}
    for gname, (dG, eG) in g395.items():
        mids, diffs, errs = [], [], []
        for a, b, d, e in zip(lo, hi, dF, eF):
            k = (gw >= a) & (gw < b)
            if k.sum() < 2:
                continue
            wgt = 1 / eG[k] ** 2
            mids.append(0.5 * (a + b))
            diffs.append(np.sum(wgt * dG[k]) / wgt.sum() - d)
            errs.append(np.hypot(1 / np.sqrt(wgt.sum()), e))
        x, y, s = np.array(mids), np.array(diffs), np.array(errs)
        coef, cov = np.polyfit(x - x.mean(), y, 1, w=1 / s, cov="unscaled")
        chi = np.sum(((y - np.polyval(coef, x - x.mean())) / s) ** 2) / (len(x) - 2)
        se = np.sqrt(cov[0, 0] * max(chi, 1.0))
        res[gname] = y
        say(f"  {gname} minus {fname}: slope {coef[0]:+.1f} +- {se:.1f} ({abs(coef[0]) / se:.2f} sigma), n {len(x)}, chi2/dof {chi:.2f}")
    y = res["ours NRS2"] - res["Sing NRS2"]
    say(f"  check: (ours - Sing) on this grid, slope {np.polyfit(np.array(mids), y, 1)[0]:+.1f}")
