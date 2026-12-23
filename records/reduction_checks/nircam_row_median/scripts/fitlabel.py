"""Row-by-row test: least-squares fit of every spectroscopic bin (and the white light) of one Stage 4 run with the
production Stage 5 model, through the visit's fitlib (which reproduces the shipped spectrum, e.g. f444w_slope
logs/s1_baseline.log: LSQ minus emcee slope 1.9 ppm/um). Writes <R>/<target>/fit/<label>.npz: wave_low, wave_hi,
depth, depth_err (ppm), residuals (nbin, n) on a common time grid with NaN where masked, t, the white light depth,
the white residuals, and the normalised light curves.
usage: fitlabel.py TARGET LABEL [NPROC]
"""
import glob
import os
import sys
from multiprocessing import get_context

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rowcfg import P, R  # noqa: E402

CHK = f"{P}/records/reduction_checks"


def adapter(target):
    """(load(path) -> dict with t, flux, err, ld_quad; fit(lc, i) -> (rp, rp_err, resid))."""
    if target == "HD189733b_F444W":
        sys.path.insert(0, f"{CHK}/HD189733b_checks/f444w_slope")
        import fitlib as fl

        def load(path):
            return fl.load(path)

        def fit(t, f, e, u):
            F = fl.Fitter(t, f, e, u)
            v = F.fit()
            return v, F
        return load, fit, fl
    return generic(target)


def generic(target):
    """The production Stage 5 model of any visit, read from its saved control files: batman transit with the orbit of
    the epf held, rp free, the Stage 4 exotic-ld quadratic coefficients held, c0 + c1 t, times (1 + r0 exp(-r1 t))
    if the epf has a ramp; the ecf's manual_clip integrations removed. Fitter: f322w2_slope/fitlib322.Fitter
    (its module period set to this visit's)."""
    import ast
    import re
    import types
    sys.path.insert(0, f"{CHK}/HD189733b_checks/f322w2_slope")
    import fitlib322 as f3
    d = f"{P}/data/inhouse_reductions/{target}/ecf/nrcalong/s5_pub/chunk00"
    epf = {}
    for ln in open(glob.glob(f"{d}/*.epf")[0]):
        s = ln.split("#")[0].split()
        if len(s) >= 2:
            epf[s[0]] = s[1]
    ecf = open(glob.glob(f"{d}/S5_*.ecf")[0]).read()
    clip = ast.literal_eval(re.search(r"(?m)^manual_clip\s+(\[.*?\]\])", ecf).group(1))
    toff, per = float(epf["time_offset"]), float(epf["per"])
    orbit = {"t0": float(epf["t0"]), "a": float(epf["a"]), "inc": float(epf["inc"])}
    ramp = "r0" in epf
    f3.PER = per
    ns = types.SimpleNamespace(ORBIT=orbit, PER=per, CLIP=0, TIME_OFFSET=toff, clip=clip, ramp=ramp)

    def load(path):
        with h5py.File(path, "r") as h:
            t = h["time"][:] - toff
            flux = h["data"][:].astype(float)
            err = h["err"][:].astype(float)
            m = h["mask"][:].astype(bool)
            out = {"wave_low": h["wave_low"][:], "wave_hi": h["wave_hi"][:], "ld_quad": h["exotic-ld_quad"][:],
                   "ypos": h["centroid_y"][:].astype(float)}
            fw = h["flux_white"][:].astype(float)
            ew = h["err_white"][:].astype(float)
            mw = h["mask_white"][:].astype(bool)
        keep = np.ones(len(t), bool)
        for a, b in clip:
            keep[a:b] = False
        flux[m] = np.nan
        err[m] = np.nan
        fw[mw] = np.nan
        out.update(t=t[keep], flux=flux[:, keep], err=err[:, keep], ypos=out["ypos"][keep], keep=keep,
                   flux_white=fw[keep], err_white=ew[keep])
        return out

    rp0 = float(epf["rp"])

    def fit(t, f, e, u):
        F = f3.Fitter(t, f, e, u, orbit=orbit, ramp=ramp)
        return fit_wide(F, rp0, ramp), F
    return load, fit, ns


def fit_wide(F, rp0, ramp):
    """fitlib322.Fitter.fit with rp bounds 0.3-3 times the epf start (its own are 0.1-0.2) and the same r1 starts."""
    from scipy.optimize import least_squares
    names = ["rp", "c0", "c1"] + (["r0", "r1"] if ramp else [])
    lo = {"rp": 0.3 * rp0, "c0": 0.9, "c1": -1, "r0": -0.05, "r1": 5.0}
    hi = {"rp": 3 * rp0, "c0": 1.1, "c1": 1, "r0": 0.05, "r1": 100.0}
    best = None
    for r1s in ((5.0, 10.0, 14.5, 25.0, 45.0, 70.0, 100.0) if ramp else (None,)):
        x0 = {"rp": rp0, "c0": 1.0, "c1": 0.0, "r0": 1e-4, "r1": r1s}

        def resid(x):
            return (F.f - F.model(dict(zip(names, x)))) / F.e
        r = least_squares(resid, [x0[k] for k in names], bounds=([lo[k] for k in names], [hi[k] for k in names]),
                          x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=20000)
        chi2 = float(np.sum(r.fun**2))
        if best is None or chi2 < best[0]:
            best = (chi2, r)
    chi2, r = best
    v = dict(zip(names, r.x))
    J = r.jac
    cov = np.linalg.inv(J.T @ J) * chi2 / (len(F.f) - len(names))
    v["rp_err"] = float(np.sqrt(cov[0, 0]))
    v["chi2"] = chi2
    return v


def one(args):
    target, t, f, e, u = args
    _, fit, _ = adapter(target)
    v, F = fit(t, f, e, u)
    good = np.isfinite(f) & np.isfinite(e)
    res = np.full(len(f), np.nan)
    res[good] = F.f - F.model(v)
    return v["rp"], v["rp_err"], res


def main():
    target, label = sys.argv[1], sys.argv[2]
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    load, _, fl = adapter(target)
    path = glob.glob(f"{R}/{target}/s4/{label}/S4_*/*/*LCData.h5")[0]
    lc = load(path)
    with h5py.File(path, "r") as h:
        fw = h["flux_white"][:].astype(float)
        ew = h["err_white"][:].astype(float)
        mw = h["mask_white"][:].astype(bool)
    if "flux_white" in lc:
        fw, ew = lc["flux_white"], lc["err_white"]
    else:
        clip = getattr(fl, "CLIP", 0)
        fw, ew, mw = fw[clip:], ew[clip:], mw[clip:]
        fw[mw] = np.nan
    nb = lc["flux"].shape[0]
    uw = np.nanmean(lc["ld_quad"], axis=0)
    jobs = [(target, lc["t"], lc["flux"][i], lc["err"][i], lc["ld_quad"][i]) for i in range(nb)]
    jobs.append((target, lc["t"], fw, ew, uw))
    with get_context("fork").Pool(nproc) as pool:
        out = pool.map(one, jobs)
    rp = np.array([o[0] for o in out])
    rpe = np.array([o[1] for o in out])
    res = np.array([o[2] for o in out])
    norm = lc["flux"] / np.nanmedian(lc["flux"], axis=1, keepdims=True)
    os.makedirs(f"{R}/{target}/fit", exist_ok=True)
    np.savez(f"{R}/{target}/fit/{label}.npz", wave_low=lc["wave_low"], wave_hi=lc["wave_hi"],
             depth=rp[:nb] ** 2 * 1e6, depth_err=2 * rp[:nb] * rpe[:nb] * 1e6, resid=res[:nb], t=lc["t"],
             white_depth=rp[nb] ** 2 * 1e6, white_err=2 * rp[nb] * rpe[nb] * 1e6, white_resid=res[nb],
             norm=norm, white_norm=fw / np.nanmedian(fw), ypos=lc["ypos"])
    print(label, "depths", np.round(rp[:nb] ** 2 * 1e6, 1), "white", round(rp[nb] ** 2 * 1e6, 1), flush=True)


if __name__ == "__main__":
    main()
