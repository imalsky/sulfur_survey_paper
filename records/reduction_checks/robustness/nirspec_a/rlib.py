"""Robustness refits of NIRSpec G395 Stage 4 science light curves (scratch; read-only on products).

Fitter extended from scratch/depth_offsets/lib.py (fit_channel): batman quadratic (orbit held) x (c0 + c1 dt [+ c2 dt^2])
x step terms (1 + s_k for t >= t_k), least squares, error from the Jacobian scaled by the reduced chi-square
(the role of the production scatter_mult). Limb darkening held, Gaussian-prior-widened, or free in [0, 1].
"""

import glob
import json
import pathlib
import re

import batman
import h5py
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

PAPER = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
PROD = PAPER / "data/inhouse_reductions"
HERE = pathlib.Path(__file__).resolve().parent
PPM = 1e6
BAND = (3.9, 4.6)


def parse_epf(path):
    out = {}
    for line in pathlib.Path(path).read_text().splitlines():
        line = line.split("#")[0].strip()
        p = line.split()
        if len(p) >= 2:
            try:
                out[p[0]] = float(p[1])
            except ValueError:
                out[p[0]] = p[1].strip("'")
    return out


def ecf_key(path, key):
    for line in pathlib.Path(path).read_text().splitlines():
        if line.split() and line.split()[0] == key:
            return line.split("#")[0].split(None, 1)[1].strip()
    return None


def lc_path(target, det, variant="sci"):
    f = sorted(glob.glob(str(PROD / target / det / f"Stage4_{variant}" / "S4_*" / "ap*" / "*LCData.h5")))
    if len(f) != 1:
        raise ValueError(f"{target} {det}: {len(f)} LCData files")
    return f[0]


def read_lc(path):
    with h5py.File(path) as h:
        d = dict(
            time=h["time"][()].astype(float), flux=h["data"][()].astype(float), err=h["err"][()].astype(float),
            mask=h["mask"][()].astype(bool), ld=h["exotic-ld_quad"][()].astype(float) if "exotic-ld_quad" in h else None,
            lo=h["wave_low"][()].astype(float), hi=h["wave_hi"][()].astype(float),
            wflux=h["flux_white"][()].astype(float), werr=h["err_white"][()].astype(float),
            wmask=h["mask_white"][()].astype(bool), cy=h["centroid_y"][()].astype(float), csy=h["centroid_sy"][()].astype(float), wld=h["exotic-ld_quad_white"][()].astype(float)[0] if "exotic-ld_quad_white" in h else None,
        )
    return d


def load_visit(target, det):
    """Production Stage 4 science light curves, the Stage 5 science set-up, the production spectrum."""
    d = read_lc(lc_path(target, det))
    top = PROD / target
    s5 = sorted(glob.glob(str(top / det / "Stage5_sci" / "chunk00" / "S5_*" / "ap*")))[0]
    epf = parse_epf(s5 + "/S5_fit_par.epf")
    ecf = glob.glob(s5 + "/S5_*.ecf")[0]
    clip = ecf_key(ecf, "manual_clip")
    clip = [] if clip in (None, "None") else [tuple(map(int, m)) for m in re.findall(r"\[(\d+),\s*(\d+)\]", clip)]
    funcs = ecf_key(ecf, "run_myfuncs").strip("[]").split(",")
    if "expramp" in funcs:
        raise ValueError("ramp visits are not handled")
    toff = epf["time_offset"]
    d["orbit"] = dict(t0=epf["t0"] + toff, per=epf["per"], a=epf["a"], inc=epf["inc"])
    d["time_offset"] = toff
    d["clip"] = clip
    # step times: epf steptime counts from the first kept integration (Eureka! StepModel after manual_clip)
    kept = np.ones(d["time"].size, bool)
    for a, b in clip:
        kept[a:b] = False
    t_first = d["time"][np.argmax(kept)]
    d["step_times"] = []
    k = 0
    while f"steptime{k}" in epf:
        d["step_times"].append(t_first + epf[f"steptime{k}"])
        k += 1
    d["target"], d["det"] = target, det
    d["wave"] = 0.5 * (d["lo"] + d["hi"])
    mode = "G395M" if d["flux"].shape[0] == 58 else "G395H"
    spec = pd.read_csv(PROD / target / "spectrum" / f"{mode}_{det.upper()}_R100.csv")
    if len(spec) != len(d["wave"]) or not np.allclose(spec["wave"], d["wave"], atol=1e-5):
        raise ValueError(f"{target} {det}: spectrum bins do not match the LCData channels")
    d["prod_rp"] = spec["rp/rs"].to_numpy()
    d["prod_depth"] = d["prod_rp"] ** 2
    d["prod_err"] = d["prod_rp"] * (spec["rp/rs_err_low"] + spec["rp/rs_err_hih"]).to_numpy()  # 2 rp * mean(err)
    return d


def tilt_step_times(d, events):
    """Absolute step times of the tilt events (the first affected integration)."""
    return [d["time"][e["first_integration"]] for e in events]


def good_mask(time, flux, err, mask, clip, trim_start_s=0.0, trim_end_s=0.0):
    good = np.isfinite(flux) & np.isfinite(err) & np.isfinite(time) & np.logical_not(mask) & (err > 0) & (flux != 0)
    for a, b in clip:
        good[a:b] = False
    if trim_start_s > 0:
        good &= time >= time[0] + trim_start_s / 86400.0
    if trim_end_s > 0:
        good &= time <= time[-1] - trim_end_s / 86400.0
    return good


def fit_channel(time, flux, err, mask, orbit, u, steps=(), clip=(), trim_start_s=0.0, trim_end_s=0.0, quad=False,
                ld_mode="fixed", ld_sigma=0.1, ramp=False, flat=False, regs=None):
    """Depth of one light curve. ld_mode: fixed | prior (Gaussian, width ld_sigma, around u) | free (uniform [0, 1]).
    Returns depth, depth error, (u1, u2), chi2, n used."""
    good = good_mask(time, flux, err, mask, clip, trim_start_s, trim_end_s)
    t, f, e = time[good], flux[good], err[good]
    med = np.median(f)
    f, e = f / med, e / med
    R = [] if regs is None else [r[good] - np.mean(r[good]) for r in regs]
    steps = [ts for ts in steps if ts > t[0]]  # a step before the first kept point is not in the data
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"], 0.0, 90.0
    q.rp, q.limb_dark, q.u = 0.1, "quadratic", list(u)
    m = batman.TransitModel(q, t)
    tm = t.mean()
    names = ["rp", "c0", "c1"] + (["c2"] if quad else []) + [f"s{k}" for k in range(len(steps))]
    x0 = [np.sqrt(abs(1 - f.min())) if False else 0.12, 1.0, 0.0] + ([0.0] if quad else []) + [0.0] * len(steps)
    lb = [0.0, 0.5, -1.0] + ([-10.0] if quad else []) + [-0.1] * len(steps)
    ub = [0.5, 1.5, 1.0] + ([10.0] if quad else []) + [0.1] * len(steps)
    if ramp:
        names += ["r0", "r1"]
        x0 += [1e-4, 30.0]
        lb += [-0.05, 5.0]
        ub += [0.05, 100.0]
    for j in range(len(R)):
        names += [f"k{j}"]
        x0 += [0.0]
        lb += [-10.0]
        ub += [10.0]
    free_ld = ld_mode in ("prior", "free")
    if flat:
        lb[2], ub[2] = -1e-12, 1e-12
    if free_ld:
        names += ["u1", "u2"]
        x0 += [float(np.clip(u[0], 0.01, 0.99)), float(np.clip(u[1], 0.01, 0.99))]
        lb += [0.0, 0.0]
        ub += [1.0, 1.0]
    idx = {n: i for i, n in enumerate(names)}
    nd = t.size

    def model(p):
        q.rp = p[0]
        if free_ld:
            q.u = [p[idx["u1"]], p[idx["u2"]]]
        dt = t - tm
        base = p[1] + p[2] * dt + (p[idx["c2"]] * dt**2 if quad else 0.0)
        for j in range(len(R)):
            base = base + p[idx[f"k{j}"]] * R[j]
        if flat:
            base = p[1] + 0.0 * dt
        lc = m.light_curve(q) * base
        for k, ts in enumerate(steps):
            lc = lc * np.where(t >= ts, 1.0 + p[idx[f"s{k}"]], 1.0)
        if ramp:
            lc = lc * (1.0 + p[idx["r0"]] * np.exp(-p[idx["r1"]] * (t - t[0])))
        return lc

    def resid(p):
        r = (model(p) - f) / e
        if ld_mode == "prior":
            r = np.concatenate([r, [(p[idx["u1"]] - u[0]) / ld_sigma, (p[idx["u2"]] - u[1]) / ld_sigma]])
        return r

    sol = least_squares(resid, x0, bounds=(lb, ub), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=4000)
    J = sol.jac
    chi2 = np.sum(sol.fun[:nd] ** 2)
    try:
        cov = np.linalg.pinv(J.T @ J) * chi2 / max(1, nd - len(x0) + (1 if flat else 0))
        srp = np.sqrt(cov[0, 0])
    except np.linalg.LinAlgError:
        srp = np.nan
    uu = (sol.x[idx["u1"]], sol.x[idx["u2"]]) if free_ld else tuple(u)
    return sol.x[0] ** 2, 2 * sol.x[0] * srp, uu, chi2, nd, bool(free_ld and any(min(abs(uu[i]), abs(1 - uu[i])) < 1e-3 for i in (0, 1)))


def fit_all(d, orbit=None, lds=None, steps=(), **kw):
    """Fit every channel of a visit dict (flux, err, mask arrays may be replaced via kw keys 'lc')."""
    lc = kw.pop("lc", d)
    orbit = d["orbit"] if orbit is None else orbit
    lds = d["ld"] if lds is None else lds
    out = [fit_channel(lc["time"], lc["flux"][k], lc["err"][k], lc["mask"][k], orbit, lds[k], steps=steps,
                       clip=d["clip"], **kw) for k in range(lc["flux"].shape[0])]
    return dict(depth=np.array([o[0] for o in out]), err=np.array([o[1] for o in out]),
                u=np.array([o[2] for o in out]), chi2=np.array([o[3] for o in out]), n=np.array([o[4] for o in out]),
                n_ld_bound=int(sum(o[5] for o in out)))


# ---------------------------------------------------------------- white light (orbit)
def fit_white(dets, fixed_aj=None, quad=False, fixed_a=None):
    """Joint white-light fit of one or more detector dicts sharing t0, a/R*, inc (free), or a, inc fixed (fixed_aj).
    Each detector has its own rp, c0, c1 (+ c2) and step terms; LD fixed at the white values.
    Returns dict(t0, a, inc, rp list, ...)."""
    per = dets[0]["orbit"]["per"]
    sets = []
    for d in dets:
        good = good_mask(d["time"], d["wflux"], d["werr"], d["wmask"], d["clip"])
        t, f, e = d["time"][good], d["wflux"][good], d["werr"][good]
        med = np.median(f)
        steps = [ts for ts in d["step_times"] if ts > t[0]]
        q = batman.TransitParams()
        o = d["orbit"]
        q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.rp, q.limb_dark, q.u = o["t0"], per, o["a"], o["inc"], 0.0, 90.0, 0.1, "quadratic", list(d["wld"])
        sets.append(dict(t=t, f=f / med, e=e / med, steps=steps, q=q, m=batman.TransitModel(q, t), tm=t.mean()))
    o0 = dets[0]["orbit"]
    # parameter layout: [t0, a, inc] (shared) + per detector [rp, c0, c1, (c2), steps...]
    x0 = [o0["t0"], o0["a"], o0["inc"]]
    lb = [o0["t0"] - 0.05, 2.0, 75.0]
    ub = [o0["t0"] + 0.05, 40.0, 90.0]
    slices = []
    for s in sets:
        i0 = len(x0)
        n = 3 + (1 if quad else 0) + len(s["steps"])
        x0 += [0.12, 1.0, 0.0] + ([0.0] if quad else []) + [0.0] * len(s["steps"])
        lb += [0.0, 0.5, -1.0] + ([-10.0] if quad else []) + [-0.1] * len(s["steps"])
        ub += [0.5, 1.5, 1.0] + ([10.0] if quad else []) + [0.1] * len(s["steps"])
        slices.append(slice(i0, i0 + n))
    x0, lb, ub = np.array(x0), np.array(lb), np.array(ub)
    freemask = np.ones(len(x0), bool)
    if fixed_aj is not None:
        x0[1], x0[2] = fixed_aj
        freemask[1:3] = False
    if fixed_a is not None:
        x0[1] = fixed_a
        freemask[1] = False

    def unpack(z):
        x = x0.copy()
        x[freemask] = z
        return x

    def resid(z):
        x = unpack(z)
        out = []
        for s, sl in zip(sets, slices):
            p = x[sl]
            q = s["q"]
            q.t0, q.a, q.inc, q.rp = x[0], x[1], x[2], p[0]
            dt = s["t"] - s["tm"]
            base = p[1] + p[2] * dt + (p[3] * dt**2 if quad else 0.0)
            lc = s["m"].light_curve(q) * base
            for k, ts in enumerate(s["steps"]):
                lc = lc * np.where(s["t"] >= ts, 1.0 + p[3 + (1 if quad else 0) + k], 1.0)
            out.append((lc - s["f"]) / s["e"])
        return np.concatenate(out)

    sol = least_squares(resid, x0[freemask], bounds=(lb[freemask], ub[freemask]), x_scale="jac", xtol=1e-13,
                        ftol=1e-13, gtol=1e-13, max_nfev=5000)
    x = unpack(sol.x)
    n = sum(s["t"].size for s in sets)
    chi2red = np.sum(sol.fun**2) / (n - len(sol.x))
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * chi2red
        sd = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        sd = np.full(len(sol.x), np.nan)
    full_sd = np.full(len(x0), np.nan)
    full_sd[freemask] = sd
    return dict(t0=x[0], a=x[1], inc=x[2], t0_err=full_sd[0], a_err=full_sd[1], inc_err=full_sd[2],
                rp=[x[sl][0] for sl in slices], chi2red=chi2red, chi2=float(np.sum(sol.fun**2)), per=per)


# ---------------------------------------------------------------- metrics
def shape_metrics(wave, delta_ppm, err_prod_ppm, err_ratio=None):
    """Offset, slope, curvature and band change of a per-bin depth change, in ppm and in median per-bin errors."""
    ok = np.isfinite(delta_ppm) & np.isfinite(err_prod_ppm)
    x, y, s = wave[ok], delta_ppm[ok], err_prod_ppm[ok]
    w = 1.0 / s**2
    med = np.median(s)
    span = x.max() - x.min()
    xm = np.sum(w * x) / np.sum(w)
    offset = np.sum(w * y) / np.sum(w)
    out = dict(n=int(ok.sum()), med_err_ppm=med, offset_ppm=offset)
    A = np.vstack([np.ones_like(x), x - xm]).T
    cov_un = np.linalg.inv(A.T @ (A * w[:, None]))
    beta = cov_un @ (A.T @ (w * y))
    res = y - A @ beta
    chi = np.sum(w * res**2) / max(1, len(x) - 2)
    out["slope_ppm_per_um"] = beta[1]
    out["slope_err"] = np.sqrt(chi * cov_un[1, 1])
    out["tilt_ppm"] = beta[1] * span
    out["tilt_over_err"] = beta[1] * span / med
    B = np.vstack([np.ones_like(x), x - xm, (x - xm) ** 2]).T
    b3 = np.linalg.solve(B.T @ (B * w[:, None]), B.T @ (w * y))
    cov3 = np.linalg.inv(B.T @ (B * w[:, None]))
    chi3 = np.sum(w * (y - B @ b3) ** 2) / max(1, len(x) - 3)
    out["curv_ppm"] = b3[2] * span**2 / 4  # quadratic term from the band centre to its edge
    out["curv_err_ppm"] = np.sqrt(chi3 * cov3[2, 2]) * span**2 / 4
    out["tilt_err_ppm"] = out["slope_err"] * span
    out["curv_over_err"] = out["curv_ppm"] / med
    resid_shape = y - B @ b3
    out["shape_rms_over_err"] = float(np.sqrt(np.sum(w * resid_shape**2) / np.sum(w)) / med)
    inb = (x >= BAND[0]) & (x <= BAND[1])
    if inb.sum() >= 3 and (~inb).sum() >= 3:
        mb = np.sum(w[inb] * y[inb]) / np.sum(w[inb])
        mr = np.sum(w[~inb] * y[~inb]) / np.sum(w[~inb])
        out["band_ppm"] = mb - mr
        out["band_err_ppm"] = np.sqrt(chi3 * (1 / np.sum(w[inb]) + 1 / np.sum(w[~inb])))
        out["band_over_err"] = (mb - mr) / med
        out["band_nbins"] = int(inb.sum())
    else:
        out["band_ppm"] = out["band_over_err"] = out["band_err_ppm"] = np.nan
        out["band_nbins"] = int(inb.sum())
    if err_ratio is not None:
        out["err_ratio_median"] = float(np.nanmedian(err_ratio))
    return out
