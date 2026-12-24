"""WASP-166b: ONE run on the current Stage 4 pub light curves with every published choice together.

Mayo orbit (a 11.57, i 88.40, t0 from offset_ladder), u1,u2 uniform 0-1, line + trace position + width terms,
error multiplier prior, posterior median (emcee, few draws) per bin; scored by compare.group_bar.
usage: w166_combined.py MODE NPROC [CHANNELS]   MODE = lsq | emcee
Time-binned by TB integrations (as ld_rule_test.py) to keep the run short.
"""
import multiprocessing, pathlib, sys, time as T
import numpy as np, pandas as pd, h5py, emcee
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_w166")
import lib as L
from lib import C, R
from offset_ladder import PPM, PUBLISHED_ORBIT, fit, transit

OUT = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
TB = 8
NW, NBURN, NSTEP = 32, 600, 1500
PRIORS = {"rp": (0.053691, 0.01), "c0": (1.0, 0.01), "c1": (0.0, 0.01), "d0": (0.0, 0.1), "d1": (0.0, 10.0)}
MULT = (1.74, 0.75)
WSTEP = np.array([1e-4, 1e-5, 1e-5, 0.01, 0.01, 1e-4, 1e-3, 0.01])
NAMES = ["rp", "c0", "c1", "u1", "u2", "d0", "d1"]
import os
SEED = int(os.environ.get('W166_SEED', 20261224))
SUF = os.environ.get('W166_SUF', '')


def binT(a, error=False):
    n = a.shape[-1] // TB * TB
    b = a[..., :n].reshape(*a.shape[:-1], -1, TB)
    if error:
        return np.sqrt(np.nansum(b**2, axis=-1)) / np.sum(np.isfinite(b), axis=-1)
    return np.nanmean(b, axis=-1)


def load():
    v = L.our_visit("WASP-166b", "nrs1")
    s = R.load_settings("WASP-166b", "nrs1")
    topdir = R.topdir_of("WASP-166b")
    with h5py.File(R.lc_file(topdir, "nrs1", "pub"), "r") as h:
        cy, csy = h["centroid_y"][()].astype(float), h["centroid_sy"][()].astype(float)
    flux = np.where(v["mask"], np.nan, v["flux"])
    sc = np.nanmedian(flux, axis=1, keepdims=True)
    return v, s, flux / sc, v["err"] / sc, [cy - np.nanmean(cy), csy - np.nanmean(csy)]


def run_channel(args):
    k, time, flux, err, decor, mode = args
    sol, names = fit(time, flux, err, PUBLISHED_ORBIT, None, decor)
    assert names == NAMES
    lsq = sol.x[0]
    if mode == "lsq":
        return k, lsq, lsq, lsq, 1.0
    t, f, e = binT(time), binT(flux), binT(err, True)
    dec = [binT(d) for d in decor]
    good = np.isfinite(f) & np.isfinite(e)
    t, f, e = t[good], f[good], e[good]
    series = [d[good] for d in dec]
    params, model = transit(t, PUBLISHED_ORBIT)
    centre = t.mean()

    def lnprob(p):
        d = dict(zip(NAMES, p[:-1])); m = p[-1]
        if not (0 <= d["u1"] <= 1 and 0 <= d["u2"] <= 1 and d["rp"] > 0 and m > 0):
            return -np.inf
        params.rp, params.u = d["rp"], [d["u1"], d["u2"]]
        lc = model.light_curve(params) * (d["c0"] + d["c1"] * (t - centre))
        for j, s_ in enumerate(series):
            lc = lc * (1.0 + d[f"d{j}"] * s_)
        lnp = -0.5 * np.sum(((lc - f) / (m * e)) ** 2) - f.size * np.log(m)
        for n, (mu, sg) in PRIORS.items():
            lnp -= 0.5 * ((d[n] - mu) / sg) ** 2
        return lnp - 0.5 * ((m - MULT[0]) / MULT[1]) ** 2

    rng = np.random.default_rng(SEED + k)
    start = np.append(sol.x, 1.0)
    w = start + WSTEP * rng.standard_normal((NW, start.size))
    w[:, 3:5] = np.clip(w[:, 3:5], 1e-3, 1 - 1e-3)
    sam = emcee.EnsembleSampler(NW, start.size, lnprob)
    sam.random_state = np.random.RandomState(SEED + k).get_state()
    sam.run_mcmc(w, NBURN + NSTEP)
    ch = sam.get_chain(discard=NBURN, flat=True)
    rp = ch[:, 0]
    lo, mid, hi = np.percentile(rp, [16, 50, 84])
    return k, lsq, mid, mid - lo, hi - mid, np.median(ch[:, -1])


def main():
    mode, nproc = sys.argv[1], int(sys.argv[2])
    chans = None if len(sys.argv) < 4 else [int(x) for x in sys.argv[3].split(",")]
    t0 = T.time()
    v, s, flux, err, decor = load()
    print("loaded", T.time() - t0, flux.shape, flush=True)
    ks = range(len(flux)) if chans is None else chans
    jobs = [(k, v["time"], flux[k], err[k], decor, mode) for k in ks]
    with multiprocessing.Pool(nproc) as p:
        rows = []
        for r in p.imap_unordered(run_channel, jobs):
            rows.append(r)
            if len(rows) % 8 == 0:
                print(len(rows), T.time() - t0, flush=True)
    rows = sorted(rows)
    if chans is not None:
        print(rows); return
    df = pd.DataFrame({"ch": [r[0] for r in rows], "lsq_rp": [r[1] for r in rows], "med_rp": [r[2] for r in rows],
                       "elo": [r[3] for r in rows], "ehi": [r[4] for r in rows]})
    df["wave_low"], df["wave_hig"] = v["lo"], v["hi"]
    df.to_csv(OUT / f"w166_combined_{mode}{SUF}.csv", index=False)
    print("wrote", T.time() - t0)


if __name__ == "__main__":
    main()
