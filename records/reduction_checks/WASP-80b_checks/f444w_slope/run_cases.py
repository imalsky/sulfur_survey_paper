"""Refit our 73 Stage 4 published-grid light curves for each named case; write logs/case_<name>.csv.

usage: run_cases.py NPROC CASE [CASE ...]   (cases: see CASES)
"""

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib80 as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
LC = F.load()
NCH = len(LC["wave_low"])
Q_THEIRS, U_THEIRS = F.their_ld()
Q_OURS = F.u_to_q(LC["ld_quad"])
SPOTCON = F.their_spotcon()
THEIR_CLIP_KEEP_SPOTMASK = F.THEIR_CLIP + [(321, 331), (357, 451)]


def u_mix(q1_from, q2_from):
    """Quadratic u from a q1 column of one table and a q2 column of another."""
    return F.q_to_u(np.column_stack([q1_from[:NCH, 0], q2_from[:NCH, 1]]))


THEIRS_ALL = dict(u=U_THEIRS, orbit=F.THEIR_EPF_ORBIT, clips=F.THEIR_CLIP, ypos=True, ywidth=True, spot=True)
CASES = {
    "base": {},
    "ld_theirs": dict(u=U_THEIRS),
    "ld_their_q1_our_q2": dict(u=u_mix(Q_THEIRS, Q_OURS)),
    "ld_our_q1_their_q2": dict(u=u_mix(Q_OURS, Q_THEIRS)),
    "ld_free": dict(fit_q=True),
    "orbit_epf": dict(orbit=F.THEIR_EPF_ORBIT),
    "orbit_table1": dict(orbit=F.TABLE1_ORBIT),
    "sys_ypos_ywidth": dict(ypos=True, ywidth=True),
    "trim_theirs": dict(clips=THEIR_CLIP_KEEP_SPOTMASK),
    "spot_unmasked": dict(clips=F.OUR_TRIM_ONLY),
    "spot_fleck": dict(clips=F.OUR_TRIM_ONLY, spot=True),
    "spot_fleck_epf_orbit": dict(clips=F.OUR_TRIM_ONLY, spot=True, orbit=F.THEIR_EPF_ORBIT),
    "all_theirs": THEIRS_ALL,
    "all_theirs_but_ld": {**THEIRS_ALL, "u": None},
    "all_theirs_but_orbit": {**THEIRS_ALL, "orbit": F.OURS_ORBIT},
    "all_theirs_but_sys": {**THEIRS_ALL, "ypos": False, "ywidth": False},
    "all_theirs_but_trim": {**THEIRS_ALL, "clips": F.OUR_TRIM_ONLY},
    "all_theirs_but_spot": {**THEIRS_ALL, "clips": THEIR_CLIP_KEEP_SPOTMASK, "spot": False},
    "all_theirs_ld_free": {**THEIRS_ALL, "u": None, "fit_q": True},
    "all_theirs_q1_free_our_q2": {**THEIRS_ALL, "u": None, "fit_q": "q1"},
    "q1_free_our_q2": dict(fit_q="q1"),
}


def one(args):
    name, ch = args
    c = dict(CASES[name])
    u = c.pop("u", None)
    u = LC["ld_quad"][ch] if u is None else u[ch]
    fit_q = c.pop("fit_q", False)
    spot = c.pop("spot", False)
    f = F.Fitter(LC, ch, u, spotcon=SPOTCON[ch] if spot else None, **c)
    v = f.fit(fit_q=fit_q)
    return {
        "ch": ch,
        **{
            k: v.get(k, np.nan)
            for k in ("rp", "rp_err", "c0", "c1", "ypos", "ywidth", "q1", "q2", "spotcon", "chi2", "n")
        },
    }


if __name__ == "__main__":
    nproc = int(sys.argv[1])
    for name in sys.argv[2:]:
        t0 = time.time()
        with Pool(nproc) as pool:
            rows = pool.map(one, [(name, ch) for ch in range(NCH)])
        df = pd.DataFrame(rows)
        df["wave"] = 0.5 * (LC["wave_low"] + LC["wave_hi"])
        df["d"] = df.rp**2 * 1e6
        df["e"] = 2 * df.rp * df.rp_err * 1e6
        df.to_csv(OUT / f"case_{name}.csv", index=False)
        print(f"{name}: {time.time() - t0:.0f} s", flush=True)
