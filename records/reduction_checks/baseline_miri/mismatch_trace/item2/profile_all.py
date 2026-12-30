"""Global ramp-rate optimum of every channel for the fixed-limb-darkening setups: profile r1 over its prior range
(5-100 per day) and keep the best chi2.  Model as Eureka!'s: batman * (c0 + c1 t) * (1 + r0 exp(-r1 t)), flat priors on
rp, c0, c1, r0 (the record/template priors on c0, c1, r0 are weak and are left out); orbit fixed as the setup's.
usage: profile_all.py RUN SETUP[,SETUP...]  -> prints per-channel table and writes profile_all_<run>.csv"""
import csv
import pathlib
import sys

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

run = pathlib.Path(sys.argv[1])
setups = sys.argv[2].split(",")
R1GRID = (5, 7, 10, 14, 20, 28, 40, 55, 75, 100)
LIT = {"t0": 59791.1120684, "inc": 87.7369, "a": 11.39}  # the record's fixed orbit (per 4.0552842 d)
PER = 4.0552842
ZEN = ("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/"
       "unpacked/miri_lrs_zenodo/miri_lrs_zenodo/Eureka!_ECF_files/WASP39b_KippingLD_spectra.txt")
KIP = ("record", "step_orbit", "step_band", "L0_noop", "T_record")  # record family: Kipping LD free with N(table, 0.1) priors, record's c0/c1/r0 priors


def rd(p):
    with open(p) as f:
        return {r["Parameter"]: float(r["Mean"]) for r in csv.DictReader(f)}


import os
ORB_FROM = os.environ.get("ORBIT_FROM")  # take the orbit from this setup's white fit (or LIT)


def channel_fits(setup):
    with h5py.File(next((run / f"Stage4_{setup}").glob("*_LCData.h5"))) as f:
        T = f["time"][()]
        D = f["data"][()]
        E = f["err"][()]
        M = f["mask"][()].astype(bool)
        U = f["exotic-ld_quad"][()] if setup not in KIP else None
        W = f["wave_mid"][()]
    if ORB_FROM == "LIT":
        t0 = LIT["t0"]
        inc, a = LIT["inc"], LIT["a"]
    elif ORB_FROM:
        orb = rd(next((run / ORB_FROM / "lsq_white").glob("S5_*/ap*_bg*/S5_lsq_fitparams_white.csv")))
        t0, inc, a = orb["t0"] + np.floor(T.min()), orb["inc"], orb["a"]
    elif setup in ("step_ld", "record"):
        t0 = LIT["t0"]
        inc, a = LIT["inc"], LIT["a"]
    else:
        orb = rd(next((run / setup / "lsq_white").glob("S5_*/ap*_bg*/S5_lsq_fitparams_white.csv")))
        t0, inc, a = orb["t0"] + np.floor(T.min()), orb["inc"], orb["a"]
    out = []
    for ch in range(28):
        ok = np.logical_and(np.logical_not(M[ch]), np.isfinite(D[ch]))
        t, d, e = T[ok], D[ch][ok], E[ch][ok]
        t_rel = t - t[0]
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = t0, PER, 0.145, a, inc, 0.0, 90.0
        kip = setup in KIP
        p.u, p.limb_dark = (list(U[ch]) if not kip else [0.1, 0.1]), "quadratic"
        mod = batman.TransitModel(p, t)
        med = np.median(d)
        dn, en = d / med, e / med
        qtab = np.genfromtxt(ZEN)[ch]
        # priors (Eureka!'s lnprob): record family c0 N(1.001,.01) c1 N(0,.01) r0 N(0,.1) q1,q2 N(table,.1); template c0 N(1,.05) c1 N(0,.01) r0 N(0,.1)
        c0m, c0s = (1.001, 0.01) if (kip or os.environ.get("REC_PRIORS")) else (1.0, 0.05)

        def model(par, r1):
            p.rp = par[0]
            if kip:
                q1, q2 = par[4], par[5]
                p.u = [2 * np.sqrt(max(q1, 1e-9)) * q2, np.sqrt(max(q1, 1e-9)) * (1 - 2 * q2)]
            return mod.light_curve(p) * (par[1] + par[2] * t_rel) * (1 + par[3] * np.exp(-r1 * t_rel))

        def resid(q, r1):
            r = (dn - model(q, r1)) / en
            pri = [(q[1] - c0m) / c0s, q[2] / 0.01, q[3] / 0.1]
            if kip:
                pri += [(q[4] - qtab[0]) / 0.1, (q[5] - qtab[1]) / 0.1]
            return np.concatenate([r, pri])

        prof = []
        for r1 in R1GRID:
            best = None
            for r0s in (0.0, 0.004, 0.02):
                x0 = [0.145, 1.0, 0.0, r0s] + ([qtab[0], qtab[1]] if kip else [])
                lo_b = [0.05, 0.5, -1, -1] + ([1e-4, 1e-4] if kip else [])
                hi_b = [0.3, 1.5, 1, 1] + ([1 - 1e-4, 1 - 1e-4] if kip else [])
                sol = least_squares(lambda q: resid(q, r1), x0, bounds=(lo_b, hi_b), x_scale=[0.01] * len(x0))
                c = float((sol.fun**2).sum())
                if best is None or c < best[0]:
                    best = (c, sol.x[0] ** 2 * 1e6)
            prof.append(best)
        chi = np.array([x[0] for x in prof])
        dep = np.array([x[1] for x in prof])
        j = int(np.argmin(chi))
        within = dep[chi - chi[j] < 1.0]
        out.append((W[ch], R1GRID[j], dep[j], within.min(), within.max(), chi.max() - chi[j]))
    return out


for s in setups:
    res = channel_fits(s)
    arr = np.array(res)
    lo = arr[:, 0] < 10
    print(f"\n{run.name} {s} (orbit from {ORB_FROM}): global-r1-optimum depth per channel (ppm); [min, max] over r1 with delta chi2 < 1; best r1")
    print(" um     best_r1  depth   d_chi2<1 range   chi2 span over grid")
    for r in res:
        print(f"{r[0]:6.3f}  {r[1]:5d}  {r[2]:8.0f}   {r[3]:8.0f} {r[4]:8.0f}   {r[5]:6.2f}")
    print(f"mean over 20 bins <10 um: {arr[lo, 2].mean():.1f}; past 10: {arr[np.logical_not(lo), 2].mean():.1f}; "
          f"mean half-range of the d_chi2<1 interval (<10 um): {np.mean((arr[lo, 4] - arr[lo, 3]) / 2):.0f} ppm")
    with open(f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2/profile_all_{run.name}_{s}_orb{ORB_FROM}.csv", "w") as fo:
        fo.write("wave,best_r1,depth,dmin,dmax,chi2span\n")
        for r in res:
            fo.write(",".join(f"{x:.6g}" for x in r) + "\n")
