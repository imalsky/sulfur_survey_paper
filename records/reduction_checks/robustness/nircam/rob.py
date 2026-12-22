"""Least-squares refits of the science-grid (Stage4_sci / Stage5_sci) NIRCam light curves under one alternative
choice at a time. Scratch; read-only on products. Model as the driver's Stage 5: batman quadratic transit x
(c0 + c1 dt [+ c2 dt^2]) x optional (1 + r0 exp(-r1 (t - t_first_kept))), orbit held, LD held (or free / prior).
Every alternative is compared with the least-squares base of the same code, never with emcee."""
import glob
import json
import re
import tomllib
from pathlib import Path

import batman
import h5py
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
DATA = PAPER / "data/inhouse_reductions"
SEC_PER_DAY = 86400.0
PPM = 1e6


# --------------------------------------------------------------------------------------------- loading
def parse_epf(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        line = line.split("#")[0].strip()
        p = line.split()
        if len(p) >= 3:
            try:
                out[p[0]] = (float(p[1]), p[2].strip("'"))
            except ValueError:
                pass
    return out


def ecf_key(path, key):
    for line in Path(path).read_text().splitlines():
        p = line.split()
        if p and p[0] == key:
            return line.split("#")[0].split(None, 1)[1].strip()
    return None


def parse_clips(txt):
    if txt in (None, "None"):
        return []
    return [(int(a), int(b)) for a, b in re.findall(r"\[(\d+),\s*(\d+)\]", txt)]


def targets_toml():
    return tomllib.loads((PAPER / "code/reduction_pipeline/targets.toml").read_text())


def load_visit(target):
    top = DATA / target / "nrcalong"
    lcf = glob.glob(str(top / "Stage4_sci/S4_*/ap*/*LCData.h5"))
    assert len(lcf) == 1, lcf
    s5 = sorted(glob.glob(str(top / "Stage5_sci/chunk00/S5_*/ap*")))[0]
    epf = parse_epf(s5 + "/S5_fit_par.epf")
    ecf = glob.glob(s5 + "/S5_*.ecf")[0]
    wdirs = sorted(glob.glob(str(top / "Stage5_white*/S5_*/ap*")))
    wecf = glob.glob(wdirs[0] + "/S5_*.ecf")[0]
    wepf = parse_epf(wdirs[0] + "/S5_fit_par.epf")
    orb = json.load(open(DATA / target / "orbit.json"))["detectors"]["nrcalong"]
    with h5py.File(lcf[0]) as h:
        d = dict(
            time=h["time"][()].astype(float), flux=h["data"][()].astype(float), err=h["err"][()].astype(float),
            mask=h["mask"][()].astype(bool), lo=h["wave_low"][()].astype(float), hi=h["wave_hi"][()].astype(float),
            ld=h["exotic-ld_quad"][()].astype(float), fw=h["flux_white"][()].astype(float),
            ew=h["err_white"][()].astype(float), mw=h["mask_white"][()].astype(bool),
            ldw=h["exotic-ld_quad_white"][()].astype(float),
        )
    d["ldw"] = d["ldw"][0] if d["ldw"].ndim == 2 else d["ldw"]
    d["wave"] = 0.5 * (d["lo"] + d["hi"])
    toff = epf["time_offset"][0]
    d["orbit"] = dict(t0=orb["t0_bmjd"], a=orb["a_rs"], inc=orb["inc"], per=epf["per"][0])
    assert abs(orb["t0_bmjd"] - (epf["t0"][0] + toff)) < 1e-6
    d["clips"] = parse_clips(ecf_key(ecf, "manual_clip"))
    d["wclips"] = parse_clips(ecf_key(wecf, "manual_clip"))
    funcs = ecf_key(ecf, "run_myfuncs").strip("[]").split(",")
    d["ramp"] = "expramp" in funcs
    d["step"] = "step" in funcs
    est = orb["estimates"]
    d["ramp_start"] = (est["r0"]["median"], est["r1"]["median"]) if "r0" in est else None
    d["target"] = target
    d["orbit_json"] = orb
    cfg = targets_toml()[target]
    d["cfg"] = cfg
    d["spot_windows"] = cfg.get("spot_windows", [])
    d["removed"] = cfg.get("removed_integrations", [])
    d["spec"] = pd.read_csv(sorted(glob.glob(str(DATA / target / "spectrum/*_R100.csv")))[0], index_col=0)
    return d


def production(d):
    """Production depth and error (ppm) per bin from the shipped spectrum csv."""
    sp = d["spec"]
    rp = sp["rp/rs"].to_numpy()
    e = 0.5 * (sp["rp/rs_err_low"].to_numpy() + sp["rp/rs_err_hih"].to_numpy())
    assert len(rp) == len(d["wave"]) and np.allclose(sp["wave_low"], d["lo"], atol=1e-5), "bin mismatch"
    return rp**2 * PPM, 2 * rp * e * PPM


# --------------------------------------------------------------------------------------------- fitting
def keep_mask(n, clips):
    k = np.ones(n, bool)
    for a, b in clips:
        k[a:b] = False
    return k


def _prep(time, flux, err, mask, clips, sigclip_mask=None):
    k = keep_mask(len(time), clips) & np.isfinite(flux) & np.isfinite(err) & np.logical_not(mask) & (err > 0)
    if sigclip_mask is not None:
        k &= sigclip_mask
    return k


def _lc_model(t, orbit, u, law=None):
    law = law or ("nonlinear" if len(u) == 4 else "quadratic")
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"], 0.0, 90.0
    q.rp, q.limb_dark, q.u = 0.1, law, list(u)
    return q, batman.TransitModel(q, t)


def fit_channel(time, flux, err, mask, clips, orbit, u, base="lin", ramp=None, ldfit=None, rp0=0.12, sigclip=None,
                nclip_iter=5, return_keep=False, r1fix=None):
    """LSQ depth of one light curve. u=(u1,u2) held; ldfit=None | ('free',) | ('prior', sigma).
    ramp = None | (r0, r1) start. sigclip = None | N (iterative N-sigma clip on the residuals of this fit).
    Returns dict(depth, derr, chi2, n, rp, u, r1)."""
    sc = None
    for it in range(nclip_iter if sigclip else 1):
        k = _prep(time, flux, err, mask, clips, sc)
        t, f, e = time[k], flux[k], err[k]
        med = np.median(f)
        f, e = f / med, e / med
        tm = t.mean()
        q, m = _lc_model(t, orbit, u)
        names = ["rp", "c0", "c1"] + (["c2"] if base == "quad" else []) + ((["r0"] if r1fix else ["r0", "r1"]) if ramp else []) \
            + (["u1", "u2"] if ldfit else [])
        x0 = {"rp": rp0, "c0": 1.0, "c1": 0.0, "c2": 0.0, "u1": u[0], "u2": u[1]}
        lb = {"rp": 0.01, "c0": 0.5, "c1": -1.0, "c2": -10.0, "u1": 0.0, "u2": -0.5}
        ub = {"rp": 0.5, "c0": 1.5, "c1": 1.0, "c2": 10.0, "u1": 1.0, "u2": 1.0}
        if ramp:
            x0.update(r0=ramp[0], r1=r1fix if r1fix else ramp[1])
            lb.update(r0=-0.05, r1=5.0)
            ub.update(r0=0.05, r1=100.0)
        ix = {n: i for i, n in enumerate(names)}

        def model(p):
            q.rp = p[0]
            if ldfit:
                q.u = [p[ix["u1"]], p[ix["u2"]]]
            s = p[1] + p[2] * (t - tm)
            if base == "quad":
                s = s + p[ix["c2"]] * (t - tm) ** 2
            lc = m.light_curve(q) * s
            if ramp:
                lc = lc * (1.0 + p[ix["r0"]] * np.exp(-(r1fix if r1fix else p[ix["r1"]]) * (t - t[0])))
            return lc

        def resid(p):
            r = (model(p) - f) / e
            if ldfit and ldfit[0] == "prior":
                r = np.concatenate([r, [(p[ix["u1"]] - u[0]) / ldfit[1], (p[ix["u2"]] - u[1]) / ldfit[1]]])
            return r

        sol = least_squares(resid, [x0[n] for n in names], bounds=([lb[n] for n in names], [ub[n] for n in names]),
                            x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=400)
        rdat = (model(sol.x) - f) / e
        if sigclip:
            sd = 1.4826 * np.median(np.abs(rdat - np.median(rdat)))
            bad = np.abs(rdat) > sigclip * sd
            # map back to the full array
            full_idx = np.flatnonzero(k)
            new_sc = np.ones(len(time), bool) if sc is None else sc.copy()
            new_sc[full_idx[bad]] = False
            if bad.sum() == 0 or (sc is not None and np.array_equal(new_sc, sc)):
                sc = new_sc
                break
            sc = new_sc
    chi2 = float(np.sum(rdat**2))
    dof = max(1, len(t) - len(names))
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac)
        srp = np.sqrt(cov[0, 0] * chi2 / dof)
    except np.linalg.LinAlgError:
        srp = np.nan
    out = dict(depth=sol.x[0] ** 2 * PPM, derr=2 * sol.x[0] * srp * PPM, chi2=chi2, n=len(t), rp=sol.x[0],
               u=(sol.x[ix["u1"]], sol.x[ix["u2"]]) if ldfit else tuple(u),
               r1=(r1fix if r1fix else sol.x[ix["r1"]]) if ramp else np.nan, k=len(names), nclip=int(0 if sc is None else (np.logical_not(sc)).sum()),
               at_bound=bool(np.any(np.isclose(sol.x, [lb[n] for n in names], atol=1e-6)
                                    | np.isclose(sol.x, [ub[n] for n in names], atol=1e-6))))
    return out


def white_fit(visits, shared=False, base="lin", ramp=False, fixed_ai=None, **kw):
    """Free-orbit LSQ white-light fit. visits: list of dicts(time, f, e, mask, clips, u, orbit0, ramp_start, per).
    shared=True: one (a, inc) across visits, t0 and rp per visit. Returns list of dicts(t0, a, inc, rp)."""
    sets = []
    for v in visits:
        k = _prep(v["time"], v["f"], v["e"], v["mask"], v["clips"], v.get("sc"))
        t, f, e = v["time"][k], v["f"][k], v["e"][k]
        med = np.median(f)
        q, m = _lc_model(t, dict(v["orbit0"], per=v["per"]), v["u"])
        sets.append(dict(t=t, f=f / med, e=e / med, q=q, m=m, tm=t.mean(), v=v, k=k))
    nv = len(sets)
    # parameter layout: [a, inc]*(1 if shared else nv); per visit: t0, rp, c0, c1, [c2], [r0, r1]
    def layout():
        names = []
        for j in range(0 if fixed_ai else (1 if shared else nv)):
            names += [f"a{j}", f"inc{j}"]
        for j in range(nv):
            names += [f"t0_{j}", f"rp_{j}", f"c0_{j}", f"c1_{j}"] + ([f"c2_{j}"] if base == "quad" else []) \
                + ([f"r0_{j}", f"r1_{j}"] if ramp else [])
        return names
    names = layout()
    ix = {n: i for i, n in enumerate(names)}
    x0, lb, ub = [], [], []
    for n in names:
        j = int(n.split("_")[-1]) if "_" in n else int(n[-1])
        v = sets[j if not (shared and n[0] in "ai") else 0]["v"]
        o = v["orbit0"]
        if n.startswith("a"):
            x0.append(o["a"]); lb.append(1.0); ub.append(100.0)
        elif n.startswith("inc"):
            x0.append(o["inc"]); lb.append(60.0); ub.append(90.0)
        elif n.startswith("t0"):
            x0.append(o["t0"]); lb.append(o["t0"] - 0.1); ub.append(o["t0"] + 0.1)
        elif n.startswith("rp"):
            x0.append(v.get("rp0", 0.12)); lb.append(0.01); ub.append(0.5)
        elif n.startswith("c0"):
            x0.append(1.0); lb.append(0.5); ub.append(1.5)
        elif n.startswith("c1"):
            x0.append(0.0); lb.append(-1.0); ub.append(1.0)
        elif n.startswith("c2"):
            x0.append(0.0); lb.append(-10.0); ub.append(10.0)
        elif n.startswith("r0"):
            x0.append(v["ramp_start"][0] if v.get("ramp_start") else 1e-3); lb.append(-0.05); ub.append(0.05)
        elif n.startswith("r1"):
            x0.append(v["ramp_start"][1] if v.get("ramp_start") else 30.0); lb.append(5.0); ub.append(100.0)

    def resid(p):
        out = []
        for j, s in enumerate(sets):
            q = s["q"]
            q.a = fixed_ai[0] if fixed_ai else p[ix[f"a{0 if shared else j}"]]
            q.inc = fixed_ai[1] if fixed_ai else p[ix[f"inc{0 if shared else j}"]]
            q.t0 = p[ix[f"t0_{j}"]]
            q.rp = p[ix[f"rp_{j}"]]
            sy = p[ix[f"c0_{j}"]] + p[ix[f"c1_{j}"]] * (s["t"] - s["tm"])
            if base == "quad":
                sy = sy + p[ix[f"c2_{j}"]] * (s["t"] - s["tm"]) ** 2
            lc = s["m"].light_curve(q) * sy
            if ramp:
                lc = lc * (1.0 + p[ix[f"r0_{j}"]] * np.exp(-p[ix[f"r1_{j}"]] * (s["t"] - s["t"][0])))
            out.append((lc - s["f"]) / s["e"])
        return np.concatenate(out)

    sol = least_squares(resid, x0, bounds=(lb, ub), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=2000)
    res = []
    for j in range(nv):
        res.append(dict(t0=sol.x[ix[f"t0_{j}"]], rp=sol.x[ix[f"rp_{j}"]],
                        a=fixed_ai[0] if fixed_ai else sol.x[ix[f"a{0 if shared else j}"]],
                        inc=fixed_ai[1] if fixed_ai else sol.x[ix[f"inc{0 if shared else j}"]],
                        ramp=(sol.x[ix[f"r0_{j}"]], sol.x[ix[f"r1_{j}"]]) if ramp else None,
                        chi2=float(np.sum(sol.fun ** 2)), n=int(sol.fun.size), k=sets[j]["k"],
                        resid=np.split(sol.fun, np.cumsum([len(s["t"]) for s in sets])[:-1])[j]))
    return res


def white_fit_clip(visits, sigclip=None, **kw):
    """white_fit with an optional iterative N-sigma clip on the white-light residuals (per visit)."""
    visits = [dict(v) for v in visits]
    res = white_fit(visits, **kw)
    if not sigclip:
        return res
    for it in range(5):
        changed = False
        for v, r in zip(visits, res):
            rr = r["resid"]
            sd = 1.4826 * np.median(np.abs(rr - np.median(rr)))
            bad = np.abs(rr) > sigclip * sd
            if bad.any():
                sc = np.ones(len(v["time"]), bool) if v.get("sc") is None else v["sc"].copy()
                sc[np.flatnonzero(r["k"])[bad]] = False
                v["sc"] = sc
                changed = True
        if not changed:
            break
        res = white_fit(visits, **kw)
    return res


# ---------------------------------------------------------------------------------------- metrics
def shape_metrics(wave, delta, sig, band_windows=None):
    """delta, sig in ppm. Verdict quantities are in units of the median per-bin error sigma_med."""
    w = 1.0 / sig**2
    smed = float(np.median(sig))
    off = float(np.sum(w * delta) / np.sum(w))
    dp = delta - off
    wc = float(np.sum(w * wave) / np.sum(w))
    x = wave - wc
    W = float(wave.max() - wave.min())
    sxx = np.sum(w * x**2)
    slope = float(np.sum(w * x * dp) / sxx)  # ppm/um
    slope_err = float(1 / np.sqrt(sxx))  # formal error of the spectrum's own slope
    dpp = dp - slope * x
    rms_shape = float(np.sqrt(np.mean((dp / sig) ** 2)))
    # curvature: weighted quadratic coefficient on the (offset, slope)-removed residual
    A = np.vstack([np.ones_like(x), x, x**2]).T
    sw = np.sqrt(w)
    coef, *_ = np.linalg.lstsq(A * sw[:, None], delta * sw, rcond=None)
    curv_half = float(coef[2] * (W / 2) ** 2)  # ppm: quadratic departure at the band edge
    # band contrast: sliding 0.3 um windows on the offset+slope-removed residual
    best = (0.0, np.nan)
    wins = [(a, a + 0.3) for a in np.arange(wave.min(), wave.max() - 0.3 + 1e-9, 0.1)]
    for a, b in wins + (band_windows or []):
        ins = (wave >= a) & (wave < b)
        if ins.sum() < 2 or ins.all():
            continue
        c = np.sum(w[ins] * dpp[ins]) / np.sum(w[ins]) - np.sum(w[~ins] * dpp[~ins]) / np.sum(w[~ins])
        if abs(c) > abs(best[0]):
            best = (float(c), 0.5 * (a + b))
    return dict(offset_ppm=off, offset_sig=off / smed, slope_ppm_um=slope, slope_err=slope_err,
                slope_band_sig=slope * W / smed, slope_z=slope / slope_err, rms_shape_sig=rms_shape,
                curv_band_sig=curv_half / smed, contrast_ppm=best[0], contrast_sig=best[0] / smed,
                contrast_center_um=best[1], resid_rms_sig=float(np.sqrt(np.mean((dpp / sig) ** 2))), sig_med_ppm=smed)
