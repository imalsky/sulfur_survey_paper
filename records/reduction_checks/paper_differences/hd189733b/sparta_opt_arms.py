"""Which part of SPARTA's optimal extraction moves the F322W2 step: its weights, on its own cleaned images.

Profile P: optimal_extract.py get_profile (median_image.npy, rows Y_CENTER +- 5, normalised per column), unshifted
(SPARTA's fitted y shifts are below 0.01 px). spectrum = sum(P img / V) / sum(P^2 / V) over the 11 rows. Arms:
  optw_const : V = 1 (profile weights alone)
  optw_err   : V = ERR^2 (the pipeline error)
  optw_model : V from SPARTA's up-the-ramp variance of (P spectrum + BKD), horne_iteration's formula, 3 iterations,
               no outlier mask (a check that the reimplementation reproduces SPARTA's own optimal spectra)
  optw_dq    : optw_model with DQ-flagged pixels given V = HIGH_ERROR^2 (optimal_extract.py passes DQ != 0 as badpix)
  optw_dqclip: optw_dq plus the 5-sigma pixel mask iterated to convergence (horne_iteration's z-score cut)
  optw_shift : optw_dqclip with the profile shifted per integration by SPARTA's fitted y (positions.txt), cubic
               interp1d with edge fill, as optimal_extract.py:108-111
Each writes arm_<name>.pkl in data.pkl format with SPARTA's bad_rows and clean_pixels, like sparta_arms.py.
usage: sparta_opt_arms.py [NPROC] [ARM,ARM,...]
"""
import glob
import pickle
import sys
from multiprocessing import get_context

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
from sparta_arms import O, W, X0, X1, clean_pixels  # noqa: E402

C, HW = 15, 5  # Y_CENTER in the cropped images (33 - 18), OPT_EXTRACT_WINDOW


def profile():
    m = np.load(f"{W}/median_image.npy")[C - HW : C + HW + 1, X0:X1]
    p = m / m.sum(axis=0)
    p[p < 0] = 0
    return p / p.sum(axis=0)


def ramp_var(model, rn, ngroups):
    """horne_iteration's variance formula (optimal_extract.py:21-23)."""
    l = np.arccosh(1 + np.abs(model) / rn**2 / 2)
    n = ngroups - 1
    num = -n * np.exp(-l * n) + np.exp(2 * l) * n + np.exp(l - l * n) * (2 + n) - np.exp(l) * (2 + n)
    return 1 / (rn**-2 * np.exp(l) * num / (np.exp(l) - 1) ** 3 / (np.exp(-l * n) + np.exp(l)))


def shifted_profiles(fn, n):
    from scipy.interpolate import interp1d
    base = fn.split("/")[-1]
    pos = {}
    for line in open(f"{W}/positions.txt"):
        if line[0] == "#":
            continue
        e = line.split()
        if e[0] == base:
            pos[int(e[1])] = 0.0 if np.isnan(float(e[2])) else float(e[2])
    P = profile()
    rows = np.arange(P.shape[0])
    f = interp1d(rows, P.T, kind="cubic", bounds_error=False, fill_value=(P[0], P[-1]))
    return np.array([f(rows + pos[i]).T for i in range(n)])


def one(fn):
    p = profile()[None]
    s = np.s_[:, C - HW : C + HW + 1, X0:X1]
    with fits.open(fn, memmap=False) as h:
        img = h["SCI"].data[s].astype(np.float64)
        err = h["ERR"].data[s].astype(np.float64)
        bkd = h["BKD"].data[s].astype(np.float64)
        rn = h["RNOISE"].data[C - HW : C + HW + 1, X0:X1].astype(np.float64)[None]
        ng = h[0].header["NGROUPS"]
        dq = h["DQ"].data[s] != 0
    out = {}
    for name, v in (("optw_const", np.ones_like(img)), ("optw_err", err**2)):
        out[name] = (p * img / v).sum(axis=1) / (p**2 / v).sum(axis=1)
        out[name + "_err"] = np.sqrt(p.sum(axis=1) / (p**2 / v).sum(axis=1))
    spec = img.sum(axis=1)
    for _ in range(3):
        v = ramp_var(p * spec[:, None, :] + bkd, rn, ng)
        v[img == 0] = 1e20
        spec = (p * img / v).sum(axis=1) / (p**2 / v).sum(axis=1)
    out["optw_model"] = spec
    out["optw_model_err"] = np.sqrt(p.sum(axis=1) / (p**2 / v).sum(axis=1))
    out["dq_frac"] = dq.mean()
    for name, clip in (("optw_dq", False), ("optw_dqclip", True), ("optw_shift", True)):
        if name == "optw_shift":
            p = shifted_profiles(fn, img.shape[0])
        spec = img.sum(axis=1)
        good = np.ones(img.shape, bool)
        for it in range(12):
            v = ramp_var(p * spec[:, None, :] + bkd, rn, ng)
            v[img == 0] = 1e20
            v[dq] = 1e20
            if clip:
                z = (img - p * spec[:, None, :]) ** 2 / v
                new = z < 25
                v[np.logical_not(new)] = 1e20
            spec = (p * img / v).sum(axis=1) / (p**2 / v).sum(axis=1)
            if clip:
                if np.array_equal(new, good) and it > 0:
                    break
                good = new
            elif it >= 2:
                break
        out[name] = spec
        out[name + "_err"] = np.sqrt(p.sum(axis=1) / (p**2 / v).sum(axis=1))
    return out


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    files = sorted(glob.glob(f"{W}/cleaned_*.fits"))
    assert len(files) == 14, len(files)
    with open(f"{W}/data.pkl", "rb") as fh:
        S = pickle.load(fh)
    keep = np.logical_not(S["bad_rows"])
    with get_context("fork").Pool(nproc) as pool:
        parts = pool.map(one, files)
    base = {k: S[k] for k in ("uncut_times", "uncut_x", "uncut_y", "wavelengths", "times", "x", "y", "bad_rows")}
    print("DQ-flagged fraction of window pixels per file:", np.round([q["dq_frac"] for q in parts], 5), flush=True)
    names = sys.argv[2].split(",") if len(sys.argv) > 2 else ("optw_const", "optw_err", "optw_model", "optw_dq", "optw_dqclip")
    for name in names:
        d = np.concatenate([q[name] for q in parts])
        e = np.concatenate([q[name + "_err"] for q in parts])
        arm = dict(base, data=clean_pixels(d[keep].copy()), errors=e[keep])
        with open(f"{O}/arm_{name}.pkl", "wb") as fh:
            pickle.dump(arm, fh)
        print(name, "written", flush=True)


if __name__ == "__main__":
    main()
