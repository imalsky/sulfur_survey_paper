"""Step 3: one change of choice at a time toward Sing et al. 2024's FIREFLy recipe, and a few unstated ones.

Each case refits every channel of both detectors by least squares; the bar uses the production errors held.
Their stated FIREFLy choices: Stagger limb darkening with q offsets, fixed (Methods); one white-light orbit
(Extended Data Table 1, estimated in s1 [E]); the spot masked or modelled by a scaled smoothed template (Methods
"Stellar Spot Crossing"); their record starts 3 integrations after ours (s1). Not stated: the baseline form
(FIREFLy's is not given; TEATRO's is quadratic), position terms.

usage: s3_cases.py   (writes logs/case_<name>.csv, logs/s3_cases.csv, logs/s3_cases.log)
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

ld = pd.read_csv(fl.LOGS / "ld_coeffs.csv")
THEIRS, WIDE, TRIM, spot_template = fl.their_orbit(), fl.WIDE, fl.TRIM, fl.spot_template
log = open(fl.LOGS / "s3_cases.log", "w")


def say(*a):
    """Print to the terminal and the log."""
    print(*a)
    print(*a, file=log)


def ucol(det, name):
    """One limb-darkening set of one detector from ld_coeffs.csv."""
    s = ld[ld.det == det]
    return s[[f"{name}_u1", f"{name}_u2"]].to_numpy()


cases = {
    "base": {},
    "ld_stagger_mu01": {"ld": "stagger_mu01"},
    "ld_stagger_mu00": {"ld": "stagger_mu00"},
    "ld_sing_mu01": {"ld": "sing_mu01"},
    "ld_sing_mu00": {"ld": "sing_mu00"},
    "ld_free": {"free_q": True},
    "orbit_theirs_E": {"orbit": "theirs"},
    "orbit_catalogue": {"orbit": "catalogue"},
    "orbit_other_detector": {"orbit": "swap"},
    "spot_wide_mask": {"clips": WIDE},
    "spot_no_mask": {"clips": []},
    "spot_template": {"clips": [], "spot": True},
    "trim_start_3": {"trim": TRIM},
    "baseline_quadratic": {"quad": True},
    "baseline_position_width": {"pos": True},
    "theirs_mu00": {"ld": "sing_mu00", "orbit": "theirs", "trim": TRIM},
    "theirs_mu01": {"ld": "sing_mu01", "orbit": "theirs", "trim": TRIM},
    "theirs_mu00_spot_template": {"ld": "sing_mu00", "orbit": "theirs", "trim": TRIM, "clips": [], "spot": True},
}
rows = []
for det in ("nrs1", "nrs2"):
    lc = fl.load(det)
    prod = fl.production(det)
    dp, ep = fl.reference(det, prod)
    w = prod.wave.to_numpy()
    other = "nrs2" if det == "nrs1" else "nrs1"
    for name, c in cases.items():
        orbit = {"theirs": THEIRS, "catalogue": fl.CATALOGUE, "swap": fl.OURS[other]}.get(c.get("orbit"), fl.OURS[det])
        u = ucol(det, c["ld"]) if "ld" in c else lc["ld_quad"]
        keep = fl.keep_mask(len(lc["t"]), c.get("clips", [fl.CLIP_PROD]), c.get("trim", 0))
        spot = spot_template(lc, orbit) if c.get("spot") else None
        res = fl.run_case(
            det,
            u,
            orbit,
            keep,
            quad=c.get("quad", False),
            pos=c.get("pos", False),
            spot=spot,
            free_q=c.get("free_q", False),
            lc=lc,
        )
        res["wave"] = w
        res.to_csv(fl.LOGS / f"case_{name}_{det}.csv", index=False)
        s = fl.bar(w, res.d.to_numpy(), prod.e.to_numpy(), dp, ep)
        rows.append(
            {
                "case": name,
                "det": det,
                "slope": s["slope"],
                "slope_err_scaled": s["slope_err_scaled"],
                "n_sigma": s["n_sigma"],
                "n_sigma_unscaled": s["n_sigma_unscaled"],
                "offset": s["offset"],
                "med_abs": s["med_abs"],
                "frac2": s["frac2"],
                "ratio": s["ratio"],
                "chi2_sum": res.chi2.sum(),
                "n_par": res.k_par.sum(),
                "n_pts": res.n.sum(),
            }
        )
        say(
            f"{det} {name:26s}: slope {s['slope']:+7.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f}; "
            f"unscaled {s['n_sigma_unscaled']:.2f}), offset {s['offset']:+7.1f}, med {s['med_abs']:.3f}, "
            f"frac2 {s['frac2']:.3f}, ratio {s['ratio']:.3f}, chi2 {res.chi2.sum():.1f}"
        )
pd.DataFrame(rows).to_csv(fl.LOGS / "s3_cases.csv", index=False)
say(f"their orbit [E]: t0 {THEIRS['t0']:.6f} a/R* {THEIRS['a']:.3f} inc {THEIRS['inc']:.3f}")
log.close()
