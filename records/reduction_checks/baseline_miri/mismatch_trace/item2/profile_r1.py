"""Profile the ramp rate r1 for one channel of the record's light curves: depth and chi2 at each fixed r1.
model = batman * (c0 + c1 t) * (1 + r0 exp(-r1 t)), t in days from the first kept point (Eureka!'s polynomial and
exponential-ramp models).  usage: profile_r1.py RUN SETUP CHANNEL"""
import csv
import pathlib
import sys

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

run = pathlib.Path(sys.argv[1])
setup = sys.argv[2]
ch = int(sys.argv[3])


def rd(p):
    with open(p) as f:
        return {r["Parameter"]: float(r["Mean"]) for r in csv.DictReader(f)}


with h5py.File(next((run / f"Stage4_{setup}").glob("*_LCData.h5"))) as f:
    t = f["time"][()]
    d = f["data"][ch]
    e = f["err"][ch]
    m = f["mask"][ch].astype(bool)
    u = f["exotic-ld_quad"][ch]
    wave = f["wave_mid"][ch]
orb = rd(next((run / setup / "lsq_white").glob("S5_*/ap*_bg*/S5_lsq_fitparams_white.csv")))
print("orbit", {k: orb[k] for k in ("t0", "inc", "a")}, "u", u, "wave", wave)
ok = np.logical_and(np.logical_not(m), np.isfinite(d))
t, d, e = t[ok], d[ok], e[ok]
t_rel = t - t[0]
p = batman.TransitParams()
p.t0 = orb["t0"] + np.floor(t.min())
p.per = 4.0552842
p.rp = 0.145
p.a = orb["a"]
p.inc = orb["inc"]
p.ecc = 0.0
p.w = 90.0
p.u = list(u)
p.limb_dark = "quadratic"
mod = batman.TransitModel(p, t)


def model(par, r1):
    rp, c0, c1, r0 = par
    p.rp = rp
    return mod.light_curve(p) * (c0 + c1 * t_rel) * (1 + r0 * np.exp(-r1 * t_rel))


med = np.median(d)
dn = d / med
en = e / med
print(f"r1     depth_ppm   chi2    (n={len(t)})")
for r1 in (3, 5, 8, 12, 20, 30, 42.5, 60, 80, 100, 150):
    best = None
    for r0s in (0.0, 0.004, -0.004, 0.01):
        sol = least_squares(lambda q: (dn - model(q, r1)) / en, [0.145, 1.0, 0.0, r0s], x_scale=[0.01, 0.01, 0.01, 0.01])
        c = (sol.fun**2).sum()
        if best is None or c < best[0]:
            best = (c, sol.x)
    print(f"{r1:6.1f}  {best[1][0] ** 2 * 1e6:9.0f}  {best[0]:9.2f}  r0 {best[1][3]:+.4f} c1 {best[1][2]:+.4f}", flush=True)
