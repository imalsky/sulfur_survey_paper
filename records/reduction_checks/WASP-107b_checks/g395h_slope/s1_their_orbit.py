"""Step 1: an orbit for the FIREFLy white light curves (Sing et al. 2024 Zenodo 10891400, Fig. 1 data).

Their Extended Data Table 1 (the FIREFLy white-light orbit) is not on disk as text, so the orbit is estimated by
fitting their published white light curves: one t0, a/R*, inc for both detectors (their table is one white-light
fit), per-detector rp, q1, q2 free (their first, free-LD pass), c0 + c1 t, the spot masked. Two masks: the
production window (their record's 800-836) and the wider NRS1 runs of the spot-window record (784-866 and
939-976). Also each detector alone. Result tagged [E] in the report.

usage: s1_their_orbit.py   (writes logs/s1_their_orbit.log, logs/their_orbit.csv)
"""

import sys
from pathlib import Path

import batman
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

ZEN = f"{fl.PAPER}/records/published_spectra/raw/zenodo_10891400"
D = pd.read_csv(f"{ZEN}/Sing_2024_Fig1_WASP107b_white_light_curve_data.csv")
t = D.iloc[:, 0].to_numpy() - 2400000.5
F = {"nrs1": D.NRS1_wlc_flux.to_numpy(), "nrs2": D.NRS2_wlc_flux.to_numpy()}
E = {"nrs1": D.NRS1_wlc_flux_err.to_numpy(), "nrs2": D.NRS2_wlc_flux_err.to_numpy()}
lc1 = fl.load("nrs1")
offset = int(round((t[0] - lc1["t"][0]) / np.median(np.diff(t))))
log = open(fl.LOGS / "s1_their_orbit.log", "w")


def say(*a):
    """Print to the terminal and the log."""
    print(*a)
    print(*a, file=log)


say(
    f"their record: {len(t)} integrations, first at our integration {offset} "
    f"(time difference {(t[0] - lc1['t'][offset]) * 86400:.2f} s)"
)
masks = {"production window": [(800, 837)], "wider NRS1 runs": [(784, 867), (939, 977)]}
rows = []
for mname, win in masks.items():
    keep = np.ones(len(t), bool)
    for a, b in win:
        keep[a:b] = False
    for dets in (("nrs1", "nrs2"), ("nrs1",), ("nrs2",)):
        tk = t[keep]
        tl = tk - tk.mean()
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u = (
            60118.4489,
            fl.PER,
            0.144,
            18.1,
            89.6,
            0,
            90,
            "quadratic",
            [0.1, 0.2],
        )
        m = batman.TransitModel(p, tk)

        def resid(x, dets=dets, keep=keep, tl=tl, p=p, m=m):
            """Normalised residuals of the joint white-light model."""
            p.t0, p.a, p.inc = x[:3]
            r = []
            for i, d in enumerate(dets):
                rp, q1, q2, c0, c1 = x[3 + 5 * i : 8 + 5 * i]
                p.rp, p.u = rp, list(fl.q_to_u(np.array([q1, q2])))
                r.append((F[d][keep] - m.light_curve(p) * (c0 + c1 * tl)) / E[d][keep])
            return np.concatenate(r)

        x0 = [60118.4489, 18.1, 89.6] + [0.144, 0.1, 0.3, 1.0, 0.0] * len(dets)
        lo = [60118.40, 10, 85] + [0.1, 0, 0, 0.9, -1] * len(dets)
        hi = [60118.50, 30, 90] + [0.2, 1, 1, 1.1, 1] * len(dets)
        r = least_squares(resid, x0, bounds=(lo, hi), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12)
        cov = np.linalg.inv(r.jac.T @ r.jac) * np.sum(r.fun**2) / (len(r.fun) - len(r.x))
        er = np.sqrt(np.diag(cov))
        b = r.x[1] * np.cos(np.radians(r.x[2]))
        row = {
            "mask": mname,
            "dets": "+".join(dets),
            "t0": r.x[0],
            "t0_err": er[0],
            "a": r.x[1],
            "a_err": er[1],
            "inc": r.x[2],
            "inc_err": er[2],
            "b": b,
            "chi2dof": np.sum(r.fun**2) / (len(r.fun) - len(r.x)),
        }
        for i, d in enumerate(dets):
            row[f"{d}_rp"], row[f"{d}_q1"], row[f"{d}_q2"] = r.x[3 + 5 * i : 6 + 5 * i]
        rows.append(row)
        say(
            f"{mname:18s} {row['dets']:9s}: t0 {r.x[0]:.6f} +- {er[0]:.6f}, a/R* {r.x[1]:.3f} +- {er[1]:.3f}, "
            f"inc {r.x[2]:.3f} +- {er[2]:.3f} (b {b:.3f}), chi2/dof {row['chi2dof']:.3f}; "
            + "; ".join(f"{d} rp {row[f'{d}_rp']:.5f} q1 {row[f'{d}_q1']:.3f} q2 {row[f'{d}_q2']:.3f}" for d in dets)
        )
pd.DataFrame(rows).to_csv(fl.LOGS / "their_orbit.csv", index=False)
say(
    "ours (orbit.json): "
    + "; ".join(f"{d} t0 {o['t0']:.6f} a/R* {o['a']:.3f} inc {o['inc']:.3f}" for d, o in fl.OURS.items())
)
log.close()
