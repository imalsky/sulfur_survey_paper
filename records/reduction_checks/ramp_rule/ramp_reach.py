"""Reach of a white-light ramp choice: for each committed white-light fit, the BIC difference (ramp minus linear) from
an r1 likelihood profile, least squares only.

Data and errors are the saved white-light table of the committed fit (masked points out, as white_bic). The model is
batman (quadratic limb darkening fitted once to the table's astrophysical model at the saved medians) times
c0 + c1 (t - mean t), times one flux step per tilt event (the table's step column gives where), times
1 + r0 exp(-r1 (t - t_first)). The scatter multiplier is profiled analytically (s^2 = chi2 / N), so
dBIC = N ln(chi2_ramp / chi2_linear) + 2 ln N. At each r1 of a log grid the other parameters are fitted by bounded
least squares (orbit inside the fit's U priors, r0 within +-0.05), from a warm start and from r0 = +-1e-3.

usage: ramp_reach.py OUT_CSV WHITE_RUN_DIR...   (each a Stage5_white/S5_*/<aperture>/ folder)
"""

import glob
import os
import sys

import batman
import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.optimize import least_squares

GRID = np.unique(np.append(np.geomspace(1.0, 500.0, 41), 100.0))  # 100: the top of the 1-100 range
R0_BOUND = 0.05


def read_epf(path):
    """The parameter rows of a Eureka! epf file, by name."""
    out = {}
    for line in open(path):
        tok = line.split()
        if tok and not tok[0].startswith("#") and len(tok) >= 3:
            out[tok[0]] = tok[1:]
    return out


def visit(run):
    """Data, errors, bounds, start and model of one committed white-light fit."""
    tab = Table.read(glob.glob(os.path.join(run, "S5_*Table_Save_white.txt"))[0], format="ascii.ecsv")
    epf = read_epf(os.path.join(run, "S5_fit_par.epf"))
    med = pd.read_csv(os.path.join(run, "S5_emcee_fitparams_white.csv")).set_index("Parameter")["50th"]
    lcerr = np.ma.filled(np.ma.asarray(tab["lcerr"], dtype=float), np.nan)
    lcdata = np.ma.filled(np.ma.asarray(tab["lcdata"], dtype=float), np.nan)
    keep = np.isfinite(lcerr) & np.isfinite(lcdata) & (lcerr > 0)
    t_all = np.asarray(tab["time"], float)
    t, y = t_all[keep], lcdata[keep]
    sig = lcerr[keep] / med["scatter_mult"]  # the table's errors carry the fitted scatter multiplier
    step_col = np.asarray(tab["step"], float)[keep] if "step" in tab.colnames else np.ones(keep.sum())
    nstep = len([k for k in med.index if k.startswith("step")])
    # each step starts where the table's step column first changes; one event per visit at most here
    starts = [int(np.argmax(np.abs(step_col - 1.0) > 0))] if nstep else []
    if nstep > 1:
        raise ValueError(f"{run}: {nstep} steps; this check handles one")
    pm = batman.TransitParams()
    pm.per, pm.ecc, pm.w, pm.limb_dark = float(epf["per"][0]), float(epf["ecc"][0]), float(epf["w"][0]), "quadratic"
    pm.u, pm.t0, pm.rp, pm.a, pm.inc = [0.1, 0.1], med["t0"], med["rp"], med["a"], med["inc"]
    bm = batman.TransitModel(pm, t)
    tl, tr = t - t_all.mean(), t - t[0]
    names = ["rp", "t0", "inc", "a", "c0", "c1"] + [f"step{i}" for i in range(nstep)]
    lo = [-np.inf] * len(names)
    hi = [np.inf] * len(names)
    for i, n in enumerate(names):
        if n in ("t0", "inc", "a") and epf[n][1].strip("'") in ("free", "white_free", "white_fixed"):
            lo[i], hi[i] = float(epf[n][2]), float(epf[n][3])
        if n.startswith("step"):
            lo[i], hi[i] = float(epf[n][2]), float(epf[n][3])

    def astro(p):
        pm.rp, pm.t0, pm.inc, pm.a = p[0], p[1], p[2], p[3]
        return bm.light_curve(pm)

    # limb darkening: fit u1, u2 to the saved astrophysical model at the medians
    ast = np.asarray(tab["astrophysical model"], float)[keep]
    p_med = np.array([med[n] for n in names])

    def ld_res(u):
        pm.u = list(u)
        return astro(p_med) - ast

    u = least_squares(ld_res, [0.1, 0.1]).x
    pm.u = list(u)

    def model(p, r0=0.0, r1=1.0):
        m = astro(p) * (p[4] + p[5] * tl)
        for i, k in enumerate(starts):
            m = m * (1.0 + p[6 + i] * (np.arange(t.size) >= k))
        return m * (1.0 + r0 * np.exp(-r1 * tr))

    model_check = float(np.max(np.abs(model(p_med) - np.asarray(tab["model"], float)[keep])))
    return dict(
        t=t,
        y=y,
        sig=sig,
        names=names,
        lo=np.array(lo),
        hi=np.array(hi),
        p_med=p_med,
        model=model,
        u=u,
        model_check=model_check,
        first_kept=int(np.argmax(keep)),
    )


def fit(v, x0, r1=None):
    """Least squares at fixed r1 (r1 None: linear). Returns (chi2, params)."""
    lo, hi = v["lo"], v["hi"]
    if r1 is not None:
        lo, hi = np.append(lo, -R0_BOUND), np.append(hi, R0_BOUND)

    def res(x):
        m = v["model"](x[: len(v["names"])], x[-1], r1) if r1 is not None else v["model"](x)
        return (v["y"] - m) / v["sig"]

    pad = 1e-9 * np.where(np.isfinite(hi - lo), hi - lo, 0.0)
    x0 = np.clip(x0, lo + pad, hi - pad)
    r = least_squares(res, x0, bounds=(lo, hi), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=20000)
    return float(np.sum(r.fun**2)), r.x


def main():
    """Profile every run and write the table."""
    rows = []
    for run in sys.argv[2:]:
        v = visit(run)
        n = v["y"].size
        chi_lin, p_lin = fit(v, v["p_med"])
        resid = (v["y"] - v["model"](p_lin)) / v["sig"]
        s = np.sqrt(chi_lin / n)
        prof, warm = [], None
        for r1 in GRID:
            best = None
            for x0 in ([warm] if warm is not None else []) + [np.append(p_lin, 1e-3), np.append(p_lin, -1e-3)]:
                c, x = fit(v, x0, r1)
                if best is None or c < best[0]:
                    best = (c, x)
            warm = best[1]
            prof.append((r1, best[0], best[1][-1]))
        prof = np.array(prof)
        row = {
            "run": run.split("inhouse_reductions/")[-1].split("/Stage5")[0],
            "n": n,
            "u1": v["u"][0],
            "u2": v["u"][1],
            "model_check": v["model_check"],
            "first_kept_index": v["first_kept"],
            "first_resid_ppm": 1e6 * (v["y"][0] - v["model"](p_lin)[0]),
            "first_resid_sigma": resid[0] / s,
        }
        for top in (100.0, 500.0):
            sel = prof[prof[:, 0] <= top * (1 + 1e-9)]
            k = int(np.argmin(sel[:, 1]))
            row[f"dbic_{int(top)}"] = n * np.log(sel[k, 1] / chi_lin) + 2 * np.log(n)
            row[f"r1_{int(top)}"], row[f"r0_ppm_{int(top)}"] = sel[k, 0], 1e6 * sel[k, 2]
        rows.append(row)
        print(
            " ".join(f"{k}={val:.4g}" if isinstance(val, float) else f"{k}={val}" for k, val in row.items()), flush=True
        )
        pd.DataFrame(prof, columns=["r1", "chi2", "r0"]).assign(chi2_linear=chi_lin, n=n).to_csv(
            sys.argv[1].replace(".csv", f"_profile_{row['run'].replace('/', '_')}.csv"), index=False
        )
    pd.DataFrame(rows).to_csv(sys.argv[1], index=False)


if __name__ == "__main__":
    main()
