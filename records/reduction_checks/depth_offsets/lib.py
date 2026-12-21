"""Least-squares refits of Stage 4 light curves for the depth-offset study (scratch; read-only on products).

Model per channel, as the driver's Stage 5: batman transit (circular, orbit held) x (c0 + c1 (t - tmean))
x step terms (1 + s_k for t > t_k) x optional exp ramp (1 + r0 exp(-r1 (t - t_first))). Free: rp, c0, c1, steps, ramp.
Limb darkening: quadratic, held at given (u1, u2) per channel, or free in [0, 1] (both).
"""

import glob
import pathlib
import re
import sys

import batman
import h5py
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

PAPER = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
FROZEN = PAPER / "scratch/depth_offsets/frozen/code/reduction_pipeline"
sys.path.insert(0, str(FROZEN))
import compare as C  # noqa: E402
import reduce as R  # noqa: E402

PPM = 1e6


def parse_epf(path):
    """Return {name: (value, kind)} from an Eureka! epf."""
    out = {}
    for line in pathlib.Path(path).read_text().splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        p = line.split()
        if len(p) >= 2:
            try:
                out[p[0]] = (float(p[1]), p[2].strip("'") if len(p) > 2 else "")
            except ValueError:
                out[p[0]] = (p[1].strip("'"), p[2].strip("'") if len(p) > 2 else "")
    return out


def parse_ecf_key(path, key):
    for line in pathlib.Path(path).read_text().splitlines():
        if line.split() and line.split()[0] == key:
            return line.split("#")[0].split(None, 1)[1].strip()
    return None


def our_visit(target, det):
    """Our Stage 4 pub light curves, S5 model, production emcee depths and the published depths (compared bins)."""
    s = R.load_settings(target, det)
    topdir = R.topdir_of(target)
    lcf = sorted(glob.glob(str(topdir / det / "Stage4_pub" / "S4_*" / "ap*" / "*LCData.h5")))
    if len(lcf) != 1:
        raise ValueError(f"{target} {det}: {len(lcf)} LCData files")
    s5 = sorted(glob.glob(str(topdir / det / "Stage5_pub" / "chunk00" / "S5_*" / "ap*")))[0]
    epf = parse_epf(glob.glob(s5 + "/S5_fit_par.epf")[0])
    ecf = glob.glob(s5 + "/S5_*.ecf")[0]
    funcs = parse_ecf_key(ecf, "run_myfuncs").strip("[]").split(",")
    clip = parse_ecf_key(ecf, "manual_clip")
    clip = [] if clip in (None, "None") else [tuple(map(int, m)) for m in re.findall(r"\[(\d+),\s*(\d+)\]", clip)]
    g = C.group_bar(topdir, det, s["pub_file"], s["nwalkers"], s["nsteps"] - s["nburn"], s["fit_band_um"])
    fits = C.fitted_rp(topdir, det, "pub", s["nwalkers"], s["nsteps"] - s["nburn"])
    with h5py.File(lcf[0]) as h:
        time = h["time"][()].astype(float)
        flux = h["data"][()].astype(float)
        err = h["err"][()].astype(float)
        mask = h["mask"][()].astype(bool)
        ld = h["exotic-ld_quad"][()].astype(float)
        lo, hi = h["wave_low"][()].astype(float), h["wave_hi"][()].astype(float)
    keep = R.in_fit_band(s["fit_band_um"], lo, hi)
    wave = 0.5 * (lo + hi)
    if not np.allclose(wave[keep], g["_plot"][0]):
        raise ValueError(f"{target} {det}: LCData channels do not match the compared bins")
    toff = epf["time_offset"][0]
    orbit = dict(t0=epf["t0"][0] + toff, per=epf["per"][0], a=epf["a"][0], inc=epf["inc"][0])
    steps = [epf[f"steptime{k}"][0] + time[0] for k in range(10) if f"steptime{k}" in epf]  # Eureka: time - time[0]
    rp = fits["rp"].to_numpy()[keep]
    e_ours = g["_plot"][4]
    wave_c, d_pub, e_pub = g["_plot"][0], g["_plot"][1], g["_plot"][2]
    return dict(
        target=target, det=det, time=time, flux=flux[keep], err=err[keep], mask=mask[keep], ld=ld[keep],
        lo=lo[keep], hi=hi[keep], wave=wave_c, orbit=orbit, steps=steps, ramp="expramp" in funcs,
        clip=clip, d_emcee=rp**2, e_ours=e_ours, d_pub=d_pub, e_pub=e_pub, offset_table=g["offset_ppm"],
        pub_file=s["pub_file"], funcs=funcs,
    )


def fit_channel(time, flux, err, mask, orbit, u, steps=(), ramp=False, clip=(), trim_days=0.0, quad=False):
    """Least-squares depth of one light curve; u = (u1, u2) held, or None for both free. Returns (depth, err, u)."""
    good = np.isfinite(flux) & np.isfinite(err) & np.isfinite(time) & np.logical_not(mask)
    good &= (time >= np.nanmin(time) + trim_days) & (err > 0) & (flux != 0)
    for a, b in clip:
        good[a:b] = False
    t, f, e = time[good], flux[good], err[good]
    med = np.median(f)
    f, e = f / med, e / med
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"], 0.0, 90.0
    q.rp, q.limb_dark, q.u = 0.1, "quadratic", [0.1, 0.1] if u is None else list(u)
    m = batman.TransitModel(q, t)
    tm = t.mean()
    names = ["rp", "c0", "c1"] + (["c2"] if quad else []) + [f"s{k}" for k in range(len(steps))]
    x0 = [0.12, 1.0, 0.0] + ([0.0] if quad else []) + [0.0] * len(steps)
    lb = [0.0, 0.5, -1.0] + ([-10.0] if quad else []) + [-0.1] * len(steps)
    ub = [0.5, 1.5, 1.0] + ([10.0] if quad else []) + [0.1] * len(steps)
    if ramp:
        names += ["r0", "r1"]
        x0 += [0.0, 20.0]
        lb += [-0.05, 5.0]
        ub += [0.05, 100.0]
    if u is None:
        names += ["u1", "u2"]
        x0 += [0.1, 0.2]
        lb += [0.0, -1.0]
        ub += [1.0, 1.0]
    idx = {n: i for i, n in enumerate(names)}

    def model(p):
        q.rp = p[0]
        if u is None:
            q.u = [p[idx["u1"]], p[idx["u2"]]]
        lc = m.light_curve(q) * (p[1] + p[2] * (t - tm) + (p[idx["c2"]] * (t - tm) ** 2 if quad else 0.0))
        for k, ts in enumerate(steps):
            lc = lc * np.where(t > ts, 1.0 + p[idx[f"s{k}"]], 1.0)
        if ramp:
            lc = lc * (1.0 + p[idx["r0"]] * np.exp(-p[idx["r1"]] * (t - t[0])))
        return lc

    # start rp from a crude depth
    sol = least_squares(lambda p: (model(p) - f) / e, x0, bounds=(lb, ub), x_scale="jac")
    J = sol.jac
    chi2 = np.sum(sol.fun**2) / max(1, t.size - len(x0))
    try:
        cov = np.linalg.inv(J.T @ J) * chi2
        srp = np.sqrt(cov[0, 0])
    except np.linalg.LinAlgError:
        srp = np.nan
    uu = (sol.x[idx["u1"]], sol.x[idx["u2"]]) if u is None else tuple(u)
    return sol.x[0] ** 2, 2 * sol.x[0] * srp, uu, np.sum(sol.fun**2)


def fit_all(time, flux, err, mask, orbit, lds, **kw):
    """Fit every channel; lds is an (n, 2) array or None (free). Returns depths, errors, coefficients, chi2."""
    out = [fit_channel(time, flux[k], err[k], mask[k], orbit, None if lds is None else lds[k], **kw)
           for k in range(len(flux))]
    return (np.array([o[0] for o in out]), np.array([o[1] for o in out]),
            np.array([o[2] for o in out]), np.array([o[3] for o in out]))


def bar_offset(d, e_ours, d_pub, e_pub):
    """Pass-bar weighted mean of d - d_pub (ppm), and its error scaled by the scatter."""
    s = np.hypot(e_ours, e_pub)
    w = 1 / s**2
    diff = d - d_pub
    off = np.sum(w * diff) / np.sum(w)
    chi2 = np.sum(w * (diff - off) ** 2) / (len(d) - 1)
    return off * PPM, np.sqrt(chi2 / np.sum(w)) * PPM


def delta(d_new, d_base, e_ours, e_pub):
    """Weighted mean change of depth (ppm) with error = weighted scatter of the per-bin change / sqrt(n)."""
    s = np.hypot(e_ours, e_pub)
    w = 1 / s**2
    dd = d_new - d_base
    m = np.sum(w * dd) / np.sum(w)
    sc = np.sqrt(np.sum(w * (dd - m) ** 2) / np.sum(w))
    return m * PPM, sc / np.sqrt(len(dd)) * PPM


def inc_from_b(a, b):
    return float(np.degrees(np.arccos(b / a)))
