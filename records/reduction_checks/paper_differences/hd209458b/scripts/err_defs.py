"""Error conventions on the xue_free dynesty fits vs Xue's published Eureka! errors: half 16-84 width, larger side,
std, full 16-84 width, quadrature of both sides, 2.5-97.5 half width (from e_std assuming Gaussian is not used),
and depth error from rp error computed as (rp+s)^2-(rp-s)^2 / 2 and as 2 rp s. Also SPARTA/Eureka arithmetic.
usage: err_defs.py JSONL LABEL"""
import json, sys
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl
rows = {x["ch"]: x for x in map(json.loads, open(sys.argv[1])) if x["label"] == sys.argv[2]}
_, _, ep = fl.reference()
ch = sorted(rows)
g = lambda k: np.array([rows[c][k] for c in ch])
half, lo, hi, sd = g("e_ppm"), g("e_lo"), g("e_hi"), g("e_std_ppm")
rp, rpe = g("rp50"), g("rp_e")
defs = {"half 16-84 (ours)": half, "larger side": np.maximum(lo, hi), "std": sd, "full 16-84": 2 * half,
        "quadrature of sides": np.hypot(lo, hi), "sqrt(2) x half": np.sqrt(2) * half,
        "2 rp s_rp": 2 * rp * rpe * 1e6, "rp err in percent units as depth": rpe * 1e2 * 1e4}
for k, v in defs.items():
    r = v / ep[ch]
    print(f"{k:34s} ratio to Xue median {np.median(r):.3f} ({r.min():.3f}-{r.max():.3f})")
