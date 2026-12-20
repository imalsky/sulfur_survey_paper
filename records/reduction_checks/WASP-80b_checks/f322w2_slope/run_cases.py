"""Refit our 100 Stage 4 published-grid light curves for each named case; write logs/case_<name>.csv.

usage: run_cases.py NPROC CASE [CASE ...]   (cases: see CASES; 'all' runs every case)
"""

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib322 as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
LC = F.load()
NCH = len(LC["wave_low"])
Q_THEIRS, U_THEIRS = F.their_ld()
assert len(Q_THEIRS) == NCH
Q_OURS = F.u_to_q(LC["ld_quad"])


def u_mix(q1_from, q2_from):
    """Quadratic u from a q1 column of one table and a q2 column of another."""
    return F.q_to_u(np.column_stack([q1_from[:, 0], q2_from[:, 1]]))


THEIRS_ALL = dict(u=U_THEIRS, orbit=F.THEIR_EPF_ORBIT, clips=F.THEIR_CLIP, ypos=True, ywidth=True)
CASES = {
    "base": {},
    "ld_theirs": dict(u=U_THEIRS),
    "ld_their_q1_our_q2": dict(u=u_mix(Q_THEIRS, Q_OURS)),
    "ld_our_q1_their_q2": dict(u=u_mix(Q_OURS, Q_THEIRS)),
    "ld_free": dict(fit_q=True),
    "q1_free_our_q2": dict(fit_q="q1"),
    "orbit_epf": dict(orbit=F.THEIR_EPF_ORBIT),
    "orbit_table1": dict(orbit=F.TABLE1_ORBIT),
    "sys_ypos_ywidth": dict(ypos=True, ywidth=True),
    "trim_theirs": dict(clips=F.THEIR_CLIP),
    "quad_trend": dict(quad=True),
    "all_theirs": THEIRS_ALL,
    "all_theirs_but_ld": {**THEIRS_ALL, "u": None},
    "all_theirs_but_orbit": {**THEIRS_ALL, "orbit": F.OURS_ORBIT},
    "all_theirs_but_sys": {**THEIRS_ALL, "ypos": False, "ywidth": False},
    "all_theirs_but_trim": {**THEIRS_ALL, "clips": F.OUR_CLIP},
    "all_theirs_ld_free": {**THEIRS_ALL, "u": None, "fit_q": True},
    "all_theirs_q1_free_our_q2": {**THEIRS_ALL, "u": None, "fit_q": "q1"},
    "all_theirs_table1_orbit": {**THEIRS_ALL, "orbit": F.TABLE1_ORBIT},
    "ld_theirs_orbit_epf": dict(u=U_THEIRS, orbit=F.THEIR_EPF_ORBIT),
    "ld_theirs_orbit_table1": dict(u=U_THEIRS, orbit=F.TABLE1_ORBIT),
    "ld_free_orbit_epf": dict(fit_q=True, orbit=F.THEIR_EPF_ORBIT),
    "q1_free_orbit_epf": dict(fit_q="q1", orbit=F.THEIR_EPF_ORBIT),
}
for n in (0, 50, 150, 200, 300):
    CASES[f"trim_{n:03d}"] = dict(clips=[(0, n)])
    CASES[f"ld_theirs_trim_{n:03d}"] = dict(u=U_THEIRS, clips=[(0, n)])


def one(args):
    name, ch = args
    c = dict(CASES[name])
    u = c.pop("u", None)
    u = LC["ld_quad"][ch] if u is None else u[ch]
    fit_q = c.pop("fit_q", False)
    f = F.Fitter(LC, ch, u, **c)
    v = f.fit(fit_q=fit_q)
    return {
        "ch": ch,
        **{
            k: v.get(k, np.nan)
            for k in ("rp", "rp_err", "c0", "c1", "c2", "ypos", "ywidth", "q1", "q1_err", "q2", "chi2", "n", "k")
        },
    }


if __name__ == "__main__":
    nproc = int(sys.argv[1])
    names = list(CASES) if sys.argv[2:] == ["all"] else sys.argv[2:]
    for name in names:
        t0 = time.time()
        with Pool(nproc) as pool:
            rows = pool.map(one, [(name, ch) for ch in range(NCH)])
        df = pd.DataFrame(rows)
        df["wave"] = 0.5 * (LC["wave_low"] + LC["wave_hi"])
        df["d"] = df.rp**2 * 1e6
        df["e"] = 2 * df.rp * df.rp_err * 1e6
        df.to_csv(OUT / f"case_{name}.csv", index=False)
        print(f"{name}: {time.time() - t0:.0f} s", flush=True)
