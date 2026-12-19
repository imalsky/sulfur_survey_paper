"""Refit our 72 F444W Stage 4 published-grid light curves for each named case; write logs/case_<name>.csv.
(The F322W2 trace's run_cases.py with the F444W fitlib and a trim scan added.)

usage: run_cases.py NPROC CASE [CASE ...]   (cases: see CASES; "all" runs every case)
"""

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
LC = F.load()
NCH = len(LC["wave_low"])
FILE = F.their_ld_file()
U_THEIRS = F.q_to_u(FILE)          # the file as Kipping q (their epf: limb_dark kipping2013)
U_FILE_AS_U = FILE.copy()          # the file read as quadratic u directly (a what-if)
U_OURS = LC["ld_quad"]

# Their fit as the text states it (Pegasus, the fiducial: Table 2 orbit, fixed ATLAS9 LD, linear trend; no trim
# stated, so their Eureka! clip), and as their Eureka! record holds it.
PEGASUS = dict(u=U_THEIRS, orbit=F.TABLE2_ORBIT, clips=F.THEIR_CLIP)
EUREKA = dict(u=U_THEIRS, orbit=F.THEIR_EPF_ORBIT, clips=F.THEIR_CLIP, ypos=True, ywidth=True)
CASES = {
    "base": {},
    "ld_theirs": dict(u=U_THEIRS),
    "ld_file_as_u": dict(u=U_FILE_AS_U),
    "ld_their_u1_our_u2": dict(u=np.column_stack([U_THEIRS[:, 0], U_OURS[:, 1]])),
    "ld_our_u1_their_u2": dict(u=np.column_stack([U_OURS[:, 0], U_THEIRS[:, 1]])),
    "ld_free": dict(fit_q=True),
    "q1_free_our_q2": dict(fit_q="q1"),
    "orbit_table2": dict(orbit=F.TABLE2_ORBIT),
    "orbit_epf": dict(orbit=F.THEIR_EPF_ORBIT),
    "orbit_table2_circular": dict(orbit={**F.TABLE2_ORBIT, "ecc": 0.0, "w": 90.0}),
    "sys_ypos_ywidth": dict(ypos=True, ywidth=True),
    "trim_theirs_150": dict(clips=F.THEIR_CLIP),
    "trim_none": dict(clips=F.NO_CLIP),
    "trim_300": dict(clips=[(0, 300)]),
    "trim_120": dict(clips=[(0, 120)]),
    "trim_140": dict(clips=[(0, 140)]),
    "trim_200": dict(clips=[(0, 200)]),
    "ld_theirs_trim_150": dict(u=U_THEIRS, clips=F.THEIR_CLIP),
    "pegasus_all": PEGASUS,
    "pegasus_but_ld": {**PEGASUS, "u": None},
    "pegasus_but_orbit": {**PEGASUS, "orbit": F.OURS_ORBIT},
    "pegasus_but_trim": {**PEGASUS, "clips": F.OUR_CLIP},
    "pegasus_no_trim": {**PEGASUS, "clips": F.NO_CLIP},
    "pegasus_ld_file_as_u": {**PEGASUS, "u": U_FILE_AS_U},
    "pegasus_ld_free": {**PEGASUS, "u": None, "fit_q": True},
    "eureka_all": EUREKA,
    "eureka_but_ld": {**EUREKA, "u": None},
    "eureka_but_orbit": {**EUREKA, "orbit": F.OURS_ORBIT},
    "eureka_but_sys": {**EUREKA, "ypos": False, "ywidth": False},
    "quad": dict(quad=True),
    "quad_ld_theirs": dict(u=U_THEIRS, quad=True),
    "quad_pegasus_all": {**PEGASUS, "quad": True},
}


def one(args):
    name, ch = args
    c = dict(CASES[name])
    u = c.pop("u", None)
    u = U_OURS[ch] if u is None else u[ch]
    fit_q = c.pop("fit_q", False)
    f = F.Fitter(LC, ch, u, **c)
    v = f.fit(fit_q=fit_q)
    return {"ch": ch, **{k: v.get(k, np.nan) for k in ("rp", "rp_err", "c0", "c1", "ypos", "ywidth", "q1", "q2",
                                                         "chi2", "n")}}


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
