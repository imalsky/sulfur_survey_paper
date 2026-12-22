"""Robustness study of the SOSS science spectra: loaders and least-squares refits on the Stage 4 sci light curves.

Model per channel, as the driver's Stage 5 (Eureka! batman_tr x polynomial [x step]): quadratic-limb-darkened circular
transit with the orbit held, (c0 + c1 dt [+ c2 dt^2]), optional step terms, errors scaled by a free multiplier (the
chi-square MLE, as the free scatter_mult of the driver's fit). Fit adapted from scratch/depth_offsets/lib.py (reproduces
production depths to about 1 ppm); this copy reads the sci grid, not the pub grid.
"""
import glob
import json
import pathlib
import re

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

PAPER = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
PROD = PAPER / "data/inhouse_reductions"
OUT = PAPER / "scratch/robustness/soss"
PPM = 1e6


def parse_epf(path):
    out = {}
    for line in pathlib.Path(path).read_text().splitlines():
        line = line.split("#")[0].strip()
        p = line.split()
        if len(p) >= 2:
            try:
                out[p[0]] = (float(p[1]), p[2].strip("'") if len(p) > 2 else "")
            except ValueError:
                out[p[0]] = (p[1].strip("'"), "")
    return out


def ecf_key(path, key):
    for line in pathlib.Path(path).read_text().splitlines():
        if line.split() and line.split()[0] == key:
            return line.split("#")[0].split(None, 1)[1].strip()
    return None


def load(target, order):
    """Stage 4 sci light curves, production orbit and clips, production spectrum (rp, errors) of one visit and order."""
    top = PROD / target
    f = glob.glob(str(top / order / "Stage4_sci/S4_*/ap*/*LCData.h5"))
    assert len(f) == 1, f
    with h5py.File(f[0]) as h:
        d = dict(time=h["time"][()].astype(float), flux=h["data"][()].astype(float), err=h["err"][()].astype(float),
                 mask=h["mask"][()].astype(bool), ld=h["exotic-ld_quad"][()].astype(float),
                 lo=h["wave_low"][()].astype(float), hi=h["wave_hi"][()].astype(float),
                 fw=h["flux_white"][()].astype(float), ew=h["err_white"][()].astype(float),
                 mw=h["mask_white"][()].astype(bool), ldw=h["exotic-ld_quad_white"][()].astype(float))
    s5 = sorted(glob.glob(str(top / order / "Stage5_sci/chunk00/S5_*/ap*")))[0]
    epf = parse_epf(s5 + "/S5_fit_par.epf")
    ecf = glob.glob(s5 + "/S5_*.ecf")[0]
    clip = ecf_key(ecf, "manual_clip")
    clip = [] if clip in (None, "None") else [tuple(map(int, m)) for m in re.findall(r"\[(\d+),\s*(\d+)\]", clip)]
    toff = epf["time_offset"][0]
    d["orbit"] = dict(t0=epf["t0"][0] + toff, per=epf["per"][0], a=epf["a"][0], inc=epf["inc"][0])
    d["clip"] = clip
    d["funcs"] = ecf_key(ecf, "run_myfuncs").strip("[]").split(",")
    d["ramp"] = "expramp" in d["funcs"]
    oj = json.loads((top / "orbit.json").read_text())
    d["events"] = [e["first_integration"] for e in oj.get("tilt_events", [])]
    d["steps_t"] = [float(d["time"][i]) for i in d["events"]]
    d["lowerr"] = oj.get("low_error_integrations", {}).get(order, [])
    d["orbit_json"] = oj["detectors"][order]
    import pandas as pd

    sp = pd.read_csv(top / "spectrum" / f"SOSS_{order.upper()}_R100.csv", index_col=0)
    d["rp_prod"] = sp["rp/rs"].to_numpy()
    d["rp_elo"], d["rp_ehi"] = sp["rp/rs_err_low"].to_numpy(), sp["rp/rs_err_hih"].to_numpy()
    d["wave"] = sp["wave"].to_numpy()
    assert np.allclose(d["wave"], 0.5 * (d["lo"] + d["hi"]), atol=1e-5), (target, order)
    d["target"], d["order"] = target, order
    rem = np.zeros(d["time"].size, bool)  # integrations the production fit removes (trim, tilt, spot window, low error)
    for a, b in clip:
        rem[a:b] = True
    d["removed"] = rem
    return d


def _model_setup(t, orbit):
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"], 0.0, 90.0
    q.rp, q.limb_dark, q.u = 0.1, "quadratic", [0.3, 0.2]
    return q, batman.TransitModel(q, t)


def _base(p, nb, dt):
    return p[1] + (p[2] * dt if nb > 1 else 0.0) + (p[3] * dt**2 if nb > 2 else 0.0)


def fit_channel(t, f, e, orbit, u0, baseline="lin", steps=(), ld="fixed", ld_sigma=0.1, clip_sigma=None):
    """Least-squares depth of one light curve (arrays already restricted to the integrations to fit).

    ld: 'fixed' at u0; 'prior' u1, u2 free with Gaussian priors (sigma ld_sigma) centred on u0; 'free' u1, u2 free
    (Kipping q1, q2 in [0, 1]). Error: chi-square-scaled covariance (data weights / s^2 plus the prior), rp row.
    clip_sigma: iterative residual clipping against the best fit (None: none).
    Returns dict(depth, err, u, s, n, rp).
    """
    t, f, e = np.asarray(t), np.asarray(f), np.asarray(e)
    med = np.median(f)
    f, e = f / med, e / med
    keep = np.ones(t.size, bool)
    nb = {"const": 1, "lin": 2, "quad": 3}[baseline]
    tm = t.mean()
    for it in range(1 + (3 if clip_sigma else 0)):
        tt, ff, ee = t[keep], f[keep], e[keep]
        q, m = _model_setup(tt, orbit)
        dt = tt - tm
        x0 = [0.12, 1.0] + [0.0] * (nb - 1) + [0.0] * len(steps)
        lb = [0.0, 0.5] + [-10.0] * (nb - 1) + [-0.1] * len(steps)
        ub = [0.5, 1.5] + [10.0] * (nb - 1) + [0.1] * len(steps)
        nld = 0
        if ld == "prior":
            x0 += list(u0)
            lb += [0.0, -1.0]
            ub += [1.5, 1.0]
            nld = 2
        elif ld == "free":
            u1, u2 = u0
            q1 = (u1 + u2) ** 2
            q2 = u1 / (2 * (u1 + u2))
            x0 += [float(np.clip(q1, 0.01, 0.99)), float(np.clip(q2, 0.01, 0.99))]
            lb += [0.0, 0.0]
            ub += [1.0, 1.0]
            nld = 2
        else:
            q.u = list(u0)
        npar = len(x0)
        steps_arr = [np.where(tt >= ts, 1.0, 0.0) for ts in steps]

        def ldp(p):
            if ld == "prior":
                return p[npar - 2], p[npar - 1]
            sq = np.sqrt(p[npar - 2])
            return 2 * sq * p[npar - 1], sq * (1 - 2 * p[npar - 1])

        def model(p):
            q.rp = p[0]
            if nld:
                q.u = list(ldp(p))
            lc = m.light_curve(q) * _base(p, nb, dt)
            for k, sa in enumerate(steps_arr):
                lc = lc * (1.0 + p[1 + nb + k] * sa)
            return lc

        s = 1.0
        for sw in range(2):  # second pass: residuals rescaled by the chi-square scale of the first

            def res(p):
                r = (model(p) - ff) / (ee * s)
                if ld == "prior":
                    r = np.concatenate([r, (np.array([p[npar - 2], p[npar - 1]]) - np.asarray(u0)) / ld_sigma])
                return r

            sol = least_squares(res, x0, bounds=(lb, ub), x_scale="jac", xtol=1e-10, ftol=1e-10, gtol=1e-10,
                                max_nfev=2000)
            x0 = list(sol.x)
            rd = (model(sol.x) - ff) / ee
            dof = max(1, tt.size - npar + (2 if ld == "prior" else 0))
            s = float(np.sqrt(np.sum(rd**2) / dof))
        J = sol.jac
        try:
            srp = float(np.sqrt(np.linalg.inv(J.T @ J)[0, 0]))
        except np.linalg.LinAlgError:
            srp = float("nan")
        if not clip_sigma or it == 3:
            break
        q2, m2 = _model_setup(t, orbit)
        q2.u = list(ldp(sol.x)) if nld else list(u0)
        q2.rp = sol.x[0]
        dt2 = t - tm
        mod = m2.light_curve(q2) * _base(sol.x, nb, dt2)
        for k, ts in enumerate(steps):
            mod = mod * (1.0 + sol.x[1 + nb + k] * np.where(t >= ts, 1.0, 0.0))
        rr = (f - mod) / (e * s)
        new = np.abs(rr) < clip_sigma
        if np.array_equal(new, keep):
            break
        keep = new
    uu = tuple(ldp(sol.x)) if nld else tuple(u0)
    return dict(depth=sol.x[0] ** 2, err=2 * sol.x[0] * srp, u=uu, s=s, n=int(keep.sum()), rp=sol.x[0])


def good(v, ch, remove=None, use_mask=True):
    """Integrations fitted for channel ch: finite, not masked by Stage 4 (unless use_mask False), not removed."""
    g = np.isfinite(v["flux"][ch]) & np.isfinite(v["err"][ch]) & np.isfinite(v["time"]) & (v["err"][ch] > 0)
    if use_mask:
        g &= ~v["mask"][ch]
    g &= ~(v["removed"] if remove is None else remove)
    return g


def fit_all(v, orbit=None, ld_arr=None, remove=None, use_mask=True, steps=None, flux=None, err=None, chans=None, **kw):
    """Fit every channel (or chans). orbit: dict or None (production); ld_arr: (n, 2) or None (production values)."""
    orbit = v["orbit"] if orbit is None else orbit
    ld_arr = v["ld"] if ld_arr is None else ld_arr
    steps = v["steps_t"] if steps is None else steps
    fl = v["flux"] if flux is None else flux
    er = v["err"] if err is None else err
    chans = range(len(fl)) if chans is None else chans
    out = {}
    for ch in chans:
        g = np.isfinite(fl[ch]) & np.isfinite(er[ch]) & np.isfinite(v["time"]) & (er[ch] > 0)
        if use_mask:
            g &= ~v["mask"][ch]
        g &= ~(v["removed"] if remove is None else remove)
        out[ch] = fit_channel(v["time"][g], fl[ch][g], er[ch][g], orbit, ld_arr[ch], steps=steps, **kw)
    return out


def arrays(res, n):
    """Per-channel dict of fits -> arrays (depth, err, s, n, u1, u2)."""
    return dict(depth=np.array([res[c]["depth"] for c in range(n)]), err=np.array([res[c]["err"] for c in range(n)]),
                s=np.array([res[c]["s"] for c in range(n)]), n=np.array([res[c]["n"] for c in range(n)]),
                u=np.array([res[c]["u"] for c in range(n)]))
