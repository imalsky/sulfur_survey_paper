"""Write the finite-difference job list around one posterior row.

Usage: make_jobs.py RUN_DIR POST_SUMMARY_JSON ROW LNM_SIGMA OUT_JSON

Steps are fractions of each parameter's weighted posterior sd: the chemistry and T-P parameters (solved cold) at
+-0.25 and +-0.5 sd; the RT-only parameters (at the reference's frozen column) at +-0.1, +-0.25 and +-0.5 sd. The mass
moves by fractions of LNM_SIGMA: in the RT only at +-0.1, 0.25, 0.5 and 1; everywhere (chemistry, T-P and RT) at
+-0.25, 0.5 and 1. Job 0 is the reference; the last two move lnZ and s_o by 1e-3 (the solver's noise floor).
"""

import json
import sys
from pathlib import Path

import numpy as np

CHEM_FRACS = (0.25, 0.5)
RT_FRACS = (0.1, 0.25, 0.5)
MASS_RT_FRACS = (0.1, 0.25, 0.5, 1.0)
MASS_ALL_FRACS = (0.25, 0.5, 1.0)
N_CHEM_TP_KINDS = ("chem", "tp")
TINY_PARAMS, TINY_STEP = ("lnZ", "s_o"), 1e-3


def main():
    """Write the job list for one posterior row."""
    run, summ, row, sig_m, outp = (
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        int(sys.argv[3]),
        float(sys.argv[4]),
        Path(sys.argv[5]),
    )
    s = json.loads(summ.read_text())
    cfgj = json.loads((run / "config.json").read_text())
    names, kinds = cfgj["inferred_param_names"], cfgj["inferred_param_kinds"]
    with np.load(run / "nautilus_posterior.npz") as d:
        if [str(n) for n in d["param_names"]] != names:
            raise SystemExit("posterior and config parameter names differ")
        th0 = np.asarray(d["theta"][row], np.float64)
        l0 = float(d["log_l"][row])
    sd = np.asarray(s["sd"])
    jobs = [{"id": 0, "label": "ref", "theta": th0.tolist(), "dlnM_all": 0.0}]
    for j, (n, k) in enumerate(zip(names, kinds)):
        if k not in N_CHEM_TP_KINDS:
            continue
        for f in CHEM_FRACS:
            for sg in (+1, -1):
                th = th0.copy()
                th[j] += sg * f * sd[j]
                jobs.append(
                    {
                        "id": len(jobs),
                        "label": f"{n} {sg * f:+.2f}sd",
                        "theta": th.tolist(),
                        "dlnM_all": 0.0,
                        "param": n,
                        "delta": sg * f * sd[j],
                    }
                )
    for f in MASS_ALL_FRACS:
        for sg in (+1, -1):
            jobs.append(
                {
                    "id": len(jobs),
                    "label": f"lnM_all {sg * f:+.2f}sigma",
                    "theta": th0.tolist(),
                    "dlnM_all": sg * f * sig_m,
                    "param": "lnM_all",
                    "delta": sg * f * sig_m,
                }
            )
    for n in TINY_PARAMS:  # the solver's noise floor: a step far below the FD steps
        th = th0.copy()
        th[names.index(n)] += TINY_STEP
        jobs.append(
            {
                "id": len(jobs),
                "label": f"{n} tiny {TINY_STEP:+g}",
                "theta": th.tolist(),
                "dlnM_all": 0.0,
                "param": n,
                "delta": TINY_STEP,
                "tiny": True,
            }
        )
    rt_steps = []
    for j, (n, k) in enumerate(zip(names, kinds)):
        if k in N_CHEM_TP_KINDS:
            continue
        for f in RT_FRACS:
            for sg in (+1, -1):
                rt_steps.append({"param": n, "delta": sg * f * sd[j]})
    for f in MASS_RT_FRACS:
        for sg in (+1, -1):
            rt_steps.append({"param": "lnM_rt", "delta": sg * f * sig_m})
    out = {
        "run": str(run),
        "row": row,
        "row_logL": l0,
        "names": names,
        "kinds": kinds,
        "post_sd": sd.tolist(),
        "lnM_sigma": sig_m,
        "jobs": jobs,
        "rt_steps": rt_steps,
    }
    outp.write_text(json.dumps(out, indent=1))
    print(
        f"row {row} logL {l0:.3f}: {len(jobs)} cold jobs ({sum(j['dlnM_all'] != 0 for j in jobs)} with the mass moved "
        f"everywhere), {len(rt_steps)} RT-only steps"
    )


if __name__ == "__main__":
    main()
