"""Joint white-light fit of all detectors of one transit visit: one orbit, one mid-transit time.

usage: white_fit.py TARGET

Shared: a/R*, inclination, mid-transit time. Per detector: Rp/R*, c0, c1 (linear baseline in time about the
detector's mean time, as Eureka!'s polynomial model), scatter_mult (error multiplier). Fixed: period, e = 0,
quadratic limb darkening from the Stage 4 white-light ExoTiC-LD values. Model and likelihood follow Eureka! 1.4
(batman_tr x polynomial; Gaussian likelihood with the multiplied errors). Starts from a Powell fit (Eureka!'s
lsq_first), then emcee. Writes TARGET/orbit.json, which Stage 5 reads.
"""
import glob
import json
import sys

import batman
import emcee
import h5py
import numpy as np
from scipy.optimize import minimize

from reduce import detectors, load_settings, newest_dir, topdir_of

DAY_PER_HOUR = 1.0 / 24.0
BJD_MINUS_BMJD = 2400000.5
BALL_REL = 1e-4  # walker start spread, relative to each parameter's scale
SEED = 1234
PRIOR_EDGE_FRAC = 0.01  # a fitted a/R* within this fraction of the prior width from a bound is refused
STEP_WINDOW = 15  # integrations on each side of a candidate step (running medians)
# A step this many sigma above the point-to-point noise (a mirror tilt event or an exposure-boundary jump) is
# fitted. WASP-39b 1366/3 shows one at 55/34 sigma; clean visits (HAT-P-30b, HAT-P-26b) stay at 4 sigma or less.
STEP_SIGMA = 10.0
MAX_STEPS = 3  # more than this many steps is not a tilt event or exposure jump: the target fails
STEP_TIME_WINDOW = 10  # step time prior: +- this many integrations around the searched step
STEP_MAX = 0.1  # uniform prior bound on the fractional step size


def read_white(topdir, det: str) -> dict:
    path = glob.glob(str(topdir / newest_dir(topdir, det, "Stage4_sci") / "*" / "S4_*_LCData.h5"))
    if len(path) != 1:
        raise FileNotFoundError(f"expected one Stage 4 sci LCData file for {det}, found {path}")
    with h5py.File(path[0], "r") as f:
        t = np.asarray(f["time"][:], dtype=np.float64)
        flux = np.asarray(f["flux_white"][:], dtype=np.float64)
        err = np.asarray(f["err_white"][:], dtype=np.float64)
        bad = np.asarray(f["mask_white"][:], dtype=bool)
        ld = np.asarray(f["exotic-ld_quad_white"][0], dtype=np.float64)
    good = np.logical_not(bad) & np.isfinite(flux) & np.isfinite(err) & np.isfinite(t)
    t, flux, err = t[good], flux[good], err[good]
    norm = flux.mean()
    return {"t": t, "flux": flux / norm, "err": err / norm, "ld": ld, "tmean": t.mean(), "n_masked": int((~good).sum())}


def step_search(d: dict, res: np.ndarray) -> dict:
    """Largest running-median step in one detector's residuals and its significance.

    step(i) = median(res[i:i+W]) - median(res[i-W:i]) with W = STEP_WINDOW integrations; significance
    = |step| / (sigma_pt * sqrt(2 / W)), sigma_pt the robust point-to-point scatter of the residuals.
    """
    w = STEP_WINDOW
    steps = np.array([np.median(res[i:i + w]) - np.median(res[i - w:i]) for i in range(w, res.size - w + 1)])
    sigma_pt = 1.4826 * np.median(np.abs(np.diff(res) - np.median(np.diff(res)))) / np.sqrt(2.0)
    k = int(np.argmax(np.abs(steps)))
    i = k + w
    return {"step": float(steps[k]), "sigma": float(abs(steps[k]) / (sigma_pt * np.sqrt(2.0 / w))),
            "index": i, "t": float(0.5 * (d["t"][i - 1] + d["t"][i])), "sigma_pt": float(sigma_pt)}


def run_fit(c: dict, lo0: list, hi0: list, x00: list, rp_rs: float, dets: list, steps: list) -> dict:
    """Joint fit: Powell start, then emcee.

    steps: one dict per step, {"t": start time, "bounds": (lo, hi), "size": {detector: start size}}.
    Parameters: t0, a, inc, the step times, then per detector rp, c0, c1, scatter_mult and the step sizes.
    Each step multiplies the model by (1 + size) from its time on, as Eureka!'s step model.
    """
    data = c["data"]
    ns = len(steps)
    lo, hi, x0 = list(lo0), list(hi0), list(x00)
    names = ["t0", "a", "inc"] + [f"step_time{n}" for n in range(ns)]
    lo += [st["bounds"][0] for st in steps]
    hi += [st["bounds"][1] for st in steps]
    x0 += [st["t"] for st in steps]
    k = len(lo)
    per = ["rp", "c0", "c1", "scatter_mult"] + [f"step{n}" for n in range(ns)]
    for d in dets:
        names += [f"{p}_{d}" for p in per]
        lo += [0.0, 0.9, -0.1, 0.01] + [-STEP_MAX] * ns
        hi += [0.5, 1.1, 0.1, 10.0] + [STEP_MAX] * ns
        x0 += [rp_rs, 1.0, 0.0, 1.0] + [st["size"][d] for st in steps]
    lo, hi, x0 = np.array(lo), np.array(hi), np.array(x0)
    n = len(per)
    models = []
    for d in data:
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = x0[0], c["period"], rp_rs, x0[1], x0[2], 0.0, 90.0
        p.limb_dark, p.u = "quadratic", list(d["ld"])
        models.append((p, batman.TransitModel(p, d["t"])))

    def model_of(x: np.ndarray, j: int) -> np.ndarray:
        d, (p, m) = data[j], models[j]
        base = k + n * j
        p.t0, p.a, p.inc, p.rp = x[0], x[1], x[2], x[base]
        out = m.light_curve(p) * (x[base + 1] + x[base + 2] * (d["t"] - d["tmean"]))
        for i in range(ns):
            out = out * (1.0 + x[base + 4 + i] * (d["t"] >= x[3 + i]))
        return out

    def lnpost(x: np.ndarray) -> float:
        if np.any(x < lo) or np.any(x > hi):
            return -np.inf
        total = 0.0
        for j, d in enumerate(data):
            sig = x[k + n * j + 3] * d["err"]
            total += -0.5 * np.sum(((d["flux"] - model_of(x, j)) / sig) ** 2 + np.log(2.0 * np.pi * sig**2))
        return total

    opt = minimize(lambda x: -lnpost(x), x0, method="Powell", bounds=list(zip(lo, hi)),
                   options={"xtol": 1e-8, "ftol": 1e-10, "maxfev": 200000})
    if not np.isfinite(-opt.fun):
        raise RuntimeError(f"least-squares start failed: {opt.message}")
    ndim = len(x0)
    nwalkers = max(c["nwalkers"], 2 * ndim + 2)
    rng = np.random.default_rng(SEED)
    scale = np.maximum(np.abs(opt.x), 1e-3)
    start = opt.x + BALL_REL * scale * rng.standard_normal((nwalkers, ndim))
    start = np.clip(start, lo + 1e-9 * (hi - lo), hi - 1e-9 * (hi - lo))
    sampler = emcee.EnsembleSampler(nwalkers, ndim, lnpost)
    sampler.run_mcmc(start, c["nsteps"], progress=False)
    chain = sampler.get_chain(discard=c["nburn"], flat=True)
    q16, q50, q84 = np.percentile(chain, [16, 50, 84], axis=0)
    est = {nm: {"median": float(m), "err_lo": float(m - a), "err_hi": float(b - m)}
           for nm, a, m, b in zip(names, q16, q50, q84)}
    res = [data[j]["flux"] - model_of(q50, j) for j in range(len(data))]
    return {"names": names, "opt": opt, "sampler": sampler, "q16": q16, "q50": q50, "q84": q84, "est": est,
            "residuals": res, "k_det": k, "n_per": n}

def main() -> None:
    target = sys.argv[1]
    topdir = topdir_of(target)
    dets = detectors(target)
    s = load_settings(target, dets[0])
    data = [read_white(topdir, d) for d in dets]
    tmin = min(d["t"].min() for d in data)
    tmax = max(d["t"].max() for d in data)
    time_offset = float(np.floor(tmin))
    for d in data:
        d["t"] = d["t"] - time_offset
        d["tmean"] -= time_offset
    t14 = s["t14_h"] * DAY_PER_HOUR
    if s.get("t0_start_bjd", 0.0) > 0:
        t0_start = s["t0_start_bjd"] - BJD_MINUS_BMJD
    else:
        t0_cat = s["t0_bjd"] - BJD_MINUS_BMJD
        epoch = round((0.5 * (tmin + tmax) - t0_cat) / s["period"])
        t0_start = t0_cat + epoch * s["period"]
    if not tmin + 0.5 * t14 < t0_start < tmax - 0.5 * t14:
        raise ValueError(f"{target}: start mid-transit {t0_start:.4f} BMJD is not inside the data span "
                         f"{tmin:.4f}-{tmax:.4f} with half a transit duration to spare; check the ephemeris")
    # Mid-transit prior: the data span less a quarter transit duration at each end.
    t0_lo, t0_hi = tmin - time_offset + 0.25 * t14, tmax - time_offset - 0.25 * t14
    a_lo, a_hi = s["a_lo_frac"] * s["a_rs"], s["a_hi_frac"] * s["a_rs"]
    common = {"data": data, "period": s["period"], "nwalkers": s["nwalkers"], "nsteps": s["nsteps"],
              "nburn": s["nburn"]}
    lo = [t0_lo, a_lo, s["inc_lo"]]
    hi = [t0_hi, a_hi, s["inc_hi"]]
    x0 = [t0_start - time_offset, s["a_rs"], min(s["inc"], s["inc_hi"] - 1e-3)]
    steps: list[dict] = []
    while True:
        fit = run_fit(common, lo, hi, x0, s["rp_rs"], dets, steps)
        search = {d: step_search(data[j], fit["residuals"][j]) for j, d in enumerate(dets)}
        if max(v["sigma"] for v in search.values()) <= STEP_SIGMA:
            break
        if len(steps) == MAX_STEPS:
            (topdir / "orbit_failed.json").write_text(json.dumps({"steps": steps, "search": search}, indent=1,
                                                                 default=float))
            raise ValueError(f"{target}: a step of {max(v['sigma'] for v in search.values()):.1f} sigma remains "
                             f"after fitting {MAX_STEPS} steps; the step rule does not cover this visit")
        best = max(search, key=lambda d: search[d]["sigma"])
        dt = np.median(np.diff(data[dets.index(best)]["t"]))
        t_new = search[best]["t"]
        for i, st in enumerate(steps):  # keep earlier steps at their fitted values as the new start
            st["t"] = float(fit["q50"][3 + i])
            st["size"] = {d: float(fit["q50"][fit["k_det"] + fit["n_per"] * j + 4 + i]) for j, d in enumerate(dets)}
        steps.append({"t": t_new, "bounds": (t_new - STEP_TIME_WINDOW * dt, t_new + STEP_TIME_WINDOW * dt),
                      "size": {d: search[d]["step"] for d in dets}, "found_by": search})
    names, opt, sampler, q16, q50, q84, est = (fit[k] for k in ("names", "opt", "sampler", "q16", "q50", "q84", "est"))
    nwalkers = sampler.nwalkers
    k_det, n_per = fit["k_det"], fit["n_per"]
    step_out = [{"t_bmjd": float(q50[3 + i] + time_offset), "t_bjd_tdb": float(q50[3 + i] + time_offset + BJD_MINUS_BMJD),
                 "t_prior_bmjd": [st["bounds"][0] + time_offset, st["bounds"][1] + time_offset],
                 "size": {d: est[f"step{i}_{d}"] for d in dets}, "search_that_found_it": st["found_by"]}
                for i, st in enumerate(steps)]
    for j, d in enumerate(dets):
        rp = q50[k_det + n_per * j]
        if abs(rp / s["rp_rs"] - 1.0) > s["rp_check_frac"]:
            raise ValueError(f"{target} {d}: white-light Rp/R* {rp:.4f} is not within {s['rp_check_frac']:.0%} of "
                             f"the catalogue {s['rp_rs']:.4f}: wrong planet or a failed fit")
    if min(q50[1] - a_lo, a_hi - q50[1]) < PRIOR_EDGE_FRAC * (a_hi - a_lo):
        raise ValueError(f"{target}: a/R* {q50[1]:.3f} sits at its prior bound [{a_lo:.2f}, {a_hi:.2f}]")
    if min(q50[0] - t0_lo, t0_hi - q50[0]) < PRIOR_EDGE_FRAC * (t0_hi - t0_lo):
        raise ValueError(f"{target}: mid-transit time sits at its prior bound")
    try:
        tau = emcee.autocorr.integrated_time(sampler.get_chain(discard=s["nburn"]), tol=0).tolist()
    except emcee.autocorr.AutocorrError as e:
        tau = str(e)
    out = {
        "target": target, "detectors": {}, "time_offset": time_offset,
        "t0_bmjd": float(q50[0] + time_offset), "t0_bjd_tdb": float(q50[0] + time_offset + BJD_MINUS_BMJD),
        "a_rs": float(q50[1]), "inc": float(q50[2]), "estimates": est,
        "start": {"t0_bmjd": float(t0_start), "a_rs": s["a_rs"], "inc": s["inc"], "rp_rs": s["rp_rs"]},
        "lsq": dict(zip(names, map(float, opt.x))),
        "steps": step_out, "step_search_final": search,
        "priors": {"t0_bmjd": [t0_lo + time_offset, t0_hi + time_offset], "a_rs": [a_lo, a_hi],
                   "inc": [s["inc_lo"], s["inc_hi"]], "rp": [0, 0.5], "c0": [0.9, 1.1], "c1": [-0.1, 0.1],
                   "scatter_mult": [0.01, 10], "step": [-STEP_MAX, STEP_MAX]},
        "sampler": {"nwalkers": nwalkers, "nsteps": s["nsteps"], "nburn": s["nburn"], "seed": SEED,
                    "acceptance_mean": float(np.mean(sampler.acceptance_fraction)), "autocorr_steps": tau},
    }
    for j, d in enumerate(dets):
        out["detectors"][d] = {"rp": float(q50[k_det + n_per * j]), "scatter_mult": float(q50[k_det + n_per * j + 3]),
                               "steps": [float(q50[k_det + n_per * j + 4 + i]) for i in range(len(steps))],
                               "n_points": int(data[j]["t"].size), "n_masked": data[j]["n_masked"],
                               "ld_quad_white": data[j]["ld"].tolist()}
    (topdir / "orbit.json").write_text(json.dumps(out, indent=1, default=float))
    print("WHITE_FIT_DONE", json.dumps({k: out[k] for k in ("t0_bjd_tdb", "a_rs", "inc")}), flush=True)


if __name__ == "__main__":
    main()
