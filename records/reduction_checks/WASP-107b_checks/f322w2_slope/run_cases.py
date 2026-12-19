"""Refit our 100 Stage 4 published-grid light curves for each named case; write logs/case_<name>.csv.

usage: run_cases.py NPROC CASE [CASE ...]   (cases: see CASES; "all" runs every case)
"""

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from eureka.lib.clipping import clip_outliers

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
LC = F.load()
NCH = len(LC["wave_low"])
U_THEIRS = F.q_to_u(F.their_ld_file())   # the file as Kipping q (their epf: limb_dark kipping2013)
U_OURS = LC["ld_quad"]


class _Log:
    def writelog(self, *a, **k):
        pass


def their_s4_clip():
    """Good-point masks after their Stage 4 clip (sigma 4, box_width 20, maxiters 20, boundary fill), run with
    Eureka! 1.4's clip_outliers on our unclipped binned light curves."""
    raw = F.load(keep_clipped=True)
    good = np.zeros_like(raw["flux"], bool)
    for ch in range(NCH):
        _, out, _ = clip_outliers(raw["flux"][ch], _Log(), 0.0, sigma=4, box_width=20, maxiters=20,
                                  boundary="fill", fill_value="mask")
        good[ch] = ~out & np.isfinite(raw["flux"][ch])
    return raw, good


# Their fit as the record holds it (S5 epf and ecf): their ATLAS limb darkening, their orbit, no clip, linear
# trend (c1 listed twice, no c2), ypos and ywidth; and with the quadratic trend the text states.
EUREKA = dict(u=U_THEIRS, orbit=F.THEIR_ORBIT, clips=F.NO_CLIP, ypos=True, ywidth=True)
CASES = {
    "base": {},
    "ld_theirs": dict(u=U_THEIRS),
    "ld_their_u1_our_u2": dict(u=np.column_stack([U_THEIRS[:, 0], U_OURS[:, 1]])),
    "ld_our_u1_their_u2": dict(u=np.column_stack([U_OURS[:, 0], U_THEIRS[:, 1]])),
    "ld_free": dict(fit_q=True),
    "q1_free_our_q2": dict(fit_q="q1"),
    "orbit_theirs": dict(orbit=F.THEIR_ORBIT),
    "orbit_theirs_circular": dict(orbit={**F.THEIR_ORBIT, "ecc": 0.0, "w": 90.0}),
    "sys_ypos_ywidth": dict(ypos=True, ywidth=True),
    "sys_quad": dict(quad=True),
    "sys_quad_ypos_ywidth": dict(quad=True, ypos=True, ywidth=True),
    "trim_none": dict(clips=F.NO_CLIP),
    "trim_180": dict(clips=[(0, 180)]),
    "s4clip_theirs": dict(s4clip=True),
    "eureka_all": EUREKA,
    "eureka_all_quad": {**EUREKA, "quad": True},
    "eureka_all_s4clip": {**EUREKA, "s4clip": True},
    "eureka_but_ld": {**EUREKA, "u": None},
    "eureka_but_orbit": {**EUREKA, "orbit": F.OURS_ORBIT},
    "eureka_but_trim": {**EUREKA, "clips": F.OUR_CLIP},
    "eureka_but_sys": {**EUREKA, "ypos": False, "ywidth": False},
    "eureka_ld_free": {**EUREKA, "u": None, "fit_q": True},
    # Added after the first pass: the file read as quadratic u (a bound), and the quadratic trend's own share.
    "ld_file_as_u": dict(u=F.their_ld_file()),
    "sys_quad_no_trim": dict(quad=True, clips=F.NO_CLIP),
    "eureka_quad_but_ld": {**EUREKA, "quad": True, "u": None},
}
RAW, GOOD = (None, None)


def one(args):
    name, ch = args
    c = dict(CASES[name])
    u = c.pop("u", None)
    u = U_OURS[ch] if u is None else u[ch]
    fit_q = c.pop("fit_q", False)
    if c.pop("s4clip", False):
        f = F.Fitter(RAW, ch, u, good=GOOD[ch], **c)
    else:
        f = F.Fitter(LC, ch, u, **c)
    v = f.fit(fit_q=fit_q)
    return {"ch": ch, **{k: v.get(k, np.nan) for k in ("rp", "rp_err", "c0", "c1", "c2", "ypos", "ywidth", "q1",
                                                         "q2", "chi2", "n")}}


if __name__ == "__main__":
    nproc = int(sys.argv[1])
    names = list(CASES) if sys.argv[2:] == ["all"] else sys.argv[2:]
    if any(CASES[n].get("s4clip") for n in names):
        RAW, GOOD = their_s4_clip()
        print(f"their S4 clip: {(~GOOD).sum()} points clipped of {GOOD.size} (ours: {LC['mask'].sum()})", flush=True)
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
