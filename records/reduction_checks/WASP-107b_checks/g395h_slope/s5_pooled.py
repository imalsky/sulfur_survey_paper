"""Step 5: the paper's limb-darkening procedure on our data with one overall offset pair for both detectors (as
stated: "an overall offset"), alone and with their orbit [E], trim and spot template; and a wavelength-shift scan
of the reference.

usage: s5_pooled.py   (writes logs/s5_pooled.log, logs/s5_pooled.csv)
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

SHIFTS_UM = np.round(np.arange(-0.003, 0.00301, 0.001), 4)
ld = pd.read_csv(fl.LOGS / "ld_coeffs.csv")
THEIRS = fl.their_orbit()
log = open(fl.LOGS / "s5_pooled.log", "w")


def say(*a):
    """Print to the terminal and the log."""
    print(*a)
    print(*a, file=log)


free = pd.concat([pd.read_csv(fl.LOGS / f"case_ld_free_{d}.csv").assign(det=d) for d in ("nrs1", "nrs2")])
rows = []
for mu in ("01", "00"):
    qs = ld[[f"stagger_mu{mu}_q1", f"stagger_mu{mu}_q2"]].to_numpy()
    off = np.median(free[["q1", "q2"]].to_numpy() - qs, axis=0)
    say(
        f"Stagger mu_min 0.{mu[1]}: overall median offset of our free fits, both detectors: dq1 {off[0]:+.4f} "
        f"dq2 {off[1]:+.4f} (paper: {fl.Q_OFFSET_SING[0]:+.4f} {fl.Q_OFFSET_SING[1]:+.4f})"
    )
    for det in ("nrs1", "nrs2"):
        lc = fl.load(det)
        prod = fl.production(det)
        dp, ep = fl.reference(det, prod)
        q = ld.loc[ld.det == det, [f"stagger_mu{mu}_q1", f"stagger_mu{mu}_q2"]].to_numpy() + off
        u = fl.q_to_u(np.clip(q, 0, 1))
        variants = {
            "overall offset": (fl.OURS[det], fl.keep_mask(len(lc["t"])), None),
            "+ their orbit [E], trim 3": (THEIRS, fl.keep_mask(len(lc["t"]), trim_start=fl.TRIM), None),
            "+ their orbit [E], trim 3, spot template": (
                THEIRS,
                fl.keep_mask(len(lc["t"]), [], fl.TRIM),
                fl.spot_template(lc, THEIRS),
            ),
        }
        for name, (orbit, keep, spot) in variants.items():
            res = fl.run_case(det, u, orbit, keep, spot=spot, lc=lc)
            s = fl.bar(prod.wave.to_numpy(), res.d.to_numpy(), prod.e.to_numpy(), dp, ep)
            rows.append(
                {
                    "mu_min": float(f"0.{mu[1]}"),
                    "det": det,
                    "case": name,
                    "slope": s["slope"],
                    "n_sigma": s["n_sigma"],
                    "offset": s["offset"],
                    "med_abs": s["med_abs"],
                    "frac2": s["frac2"],
                    "ratio": s["ratio"],
                    "chi2": res.chi2.sum(),
                }
            )
            say(
                f"  {det} {name:42s}: slope {s['slope']:+6.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f}), "
                f"offset {s['offset']:+6.1f}, med {s['med_abs']:.3f}, frac2 {s['frac2']:.3f}, ratio {s['ratio']:.3f}, "
                f"chi2 {res.chi2.sum():.1f}"
            )
pd.DataFrame(rows).to_csv(fl.LOGS / "s5_pooled.csv", index=False)

say("\nReference shifted in wavelength (interpolated), production depths:")
for det in ("nrs1", "nrs2"):
    prod = fl.production(det)
    dp, ep = fl.reference(det, prod)
    w = prod.wave.to_numpy()
    out = []
    for sh in SHIFTS_UM:
        dps = np.interp(w + sh, w, dp)
        k = (w + sh >= w[0]) & (w + sh <= w[-1])
        s = fl.bar(w[k], prod.d.to_numpy()[k], prod.e.to_numpy()[k], dps[k], ep[k])
        out.append(f"{sh * 1e4:+.0f} A: {s['slope']:+.1f} ({s['n_sigma']:.2f}, rms {np.std(s['diff']):.0f})")
    say(f"  {det}: " + "; ".join(out))
log.close()
