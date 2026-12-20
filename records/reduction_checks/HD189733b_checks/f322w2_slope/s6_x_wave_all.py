"""Step 2c: x position terms and Zhang's wavelength map (Stage 4 reruns of run_s4.sh), then all of Zhang's stated
choices at once.

usage: s6_x_wave_all.py WORK_DIR   (the folder run_s4.sh wrote into)
"Zhang all": Stagger u1 fixed, u2 free; a/R* 8.884, b 0.66655; their eq. 1 additive form with x, y and time; their
spot phases; their bins pinned to our columns through SPARTA's 2024 map; start trim 30 min (Fu et al. 2024 analysis
C, their SPARTA reduction; Zhang et al. 2025 state none).
"""

from pathlib import Path
import glob
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib322 import LOGS, ORBIT, PER, fit_all, line, load  # noqa: E402

work = sys.argv[1]
base = pd.read_csv(f"{LOGS}/s1_baseline.csv")
ld = pd.read_csv(f"{LOGS}/s2_ld.csv")
wave, d0, e0 = base.wave.to_numpy(), base.d_lsq.to_numpy(), base.e_emcee.to_numpy()
dp, ep = base.d_pub.to_numpy(), base.e_pub.to_numpy()
u_stag = ld[["u1_stag", "u2_stag"]].to_numpy()
T0 = ORBIT["t0"]
A_Z, B_Z = 0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671)
ORB_Z = {"t0": T0, "a": A_Z, "inc": float(np.degrees(np.arccos(B_Z / A_Z)))}
WIN_Z = (T0 - 0.000519 * PER, T0 + 0.00695 * PER)
DT = 3.75 / 86400


def lcf(label):
    """LCData of one rerun."""
    return glob.glob(f"{work}/{label}/nrcalong/Stage4_pub/S4_*/ap9_bg14/*_LCData.h5")[0]


res = {"wave": wave}


def run(name, data, **kw):
    """Refit every bin and log the change from the baseline."""
    fitkw = kw.pop("fitkw", {})
    r = fit_all(data, fitkw=fitkw, **kw)
    d = r.depth.to_numpy()
    print(line(name, wave, d, d0, e0, dp, ep, f"; median err {np.median(r.depth_err):.1f}"), flush=True)
    res[name] = d
    return d


lb = load(lcf("base"))
print(
    "rerun base: x drift std %.4f px, range %.4f to %.4f; y std %.4f px"
    % (np.nanstd(lb["xpos"]), np.nanmin(lb["xpos"]), np.nanmax(lb["xpos"]), np.nanstd(lb["ypos"]))
)
print(
    "rerun base minus production light curves: max |flux diff| / flux = %.2e"
    % np.nanmax(np.abs(lb["flux"] / load()["flux"] - 1))
)
run("rerun base (drift on)", lb)
run("+ x linear", lb, xpos=lb["xpos"])
run("+ x and y linear", lb, xpos=lb["xpos"], ypos=lb["ypos"])
run("+ x, y linear, additive (Zhang eq. 1)", lb, xpos=lb["xpos"], ypos=lb["ypos"], additive=True)
lp = load(lcf("pinned"))
print(
    "pinned bins: %.6f-%.6f first, %.6f-%.6f last"
    % (lp["wave_low"][0], lp["wave_hi"][0], lp["wave_low"][-1], lp["wave_hi"][-1])
)
run("Zhang's bins on our columns (SPARTA 2024 map)", lp)

zk = dict(u=u_stag, fitkw=dict(fit_u2=True), orbit=ORB_Z, additive=True)
lpz = load(lcf("pinned"), spot_int=None, spot_time=WIN_Z)
lbz = load(lcf("base"), spot_int=None, spot_time=WIN_Z)
run("Zhang all", lpz, xpos=lpz["xpos"], ypos=lpz["ypos"], **zk)
run(
    "Zhang all, r1 1-1000/day",
    lpz,
    xpos=lpz["xpos"],
    ypos=lpz["ypos"],
    u=u_stag,
    orbit=ORB_Z,
    additive=True,
    fitkw=dict(fit_u2=True, r1_bounds=(1.0, 1000.0), r1_starts=(1, 3, 5, 10, 14.5, 30, 100, 300, 1000)),
)
lp0 = load(lcf("pinned"), trim=0, spot_int=None, spot_time=WIN_Z)
run("Zhang all, no start trim", lp0, xpos=lp0["xpos"], ypos=lp0["ypos"], **zk)
run(
    "Zhang all, t0 +3.75 s",
    lpz,
    xpos=lpz["xpos"],
    ypos=lpz["ypos"],
    u=u_stag,
    additive=True,
    orbit={**ORB_Z, "t0": T0 + DT},
    fitkw=dict(fit_u2=True),
)
run(
    "Zhang all, t0 -3.75 s",
    lpz,
    xpos=lpz["xpos"],
    ypos=lpz["ypos"],
    u=u_stag,
    additive=True,
    orbit={**ORB_Z, "t0": T0 - DT},
    fitkw=dict(fit_u2=True),
)
run("Zhang all but our limb darkening", lpz, xpos=lpz["xpos"], ypos=lpz["ypos"], orbit=ORB_Z, additive=True)
run(
    "Zhang all but our orbit", lpz, xpos=lpz["xpos"], ypos=lpz["ypos"], u=u_stag, additive=True, fitkw=dict(fit_u2=True)
)
run("Zhang all but our bins", lbz, xpos=lbz["xpos"], ypos=lbz["ypos"], **zk)
pd.DataFrame(res).to_csv(f"{LOGS}/s6_x_wave_all.csv", index=False)
