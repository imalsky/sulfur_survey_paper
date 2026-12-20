"""emcee refits of our Stage 4 `pub` light curves, one change at a time from the production model.

The control copies production Stage 5 (ecf/mirimage/s5_pub): batman quadratic transit with limb darkening fixed at
the Stage 4 ExoTiC-LD (MPS-ATLAS set 1) values, polynomial c0 + c1 (t - mean t), ramp 1 + r0 exp(-r1 (t - t_250)),
manual_clip [[0, 250]], the Stage 4 mask, errors times a fitted scatter_mult. Priors as the production epf: rp N(0.1462,
0.01), c0 N(1, 0.05), c1 N(0, 0.01), r0 U(-0.05, 0.05), r1 U(5, 100), scatter_mult N(1.1, 1) and positive.
50 walkers, 9000 steps, 2000 burn-in, as production; the walkers start in a small ball about the least-squares
optimum. Depth = rp median squared; error = 2 rp (84th - 16th)/2, as compare.py.

Variants (each one change from the control unless named 'all'):
  control      production
  c2           + c2 (t - mean t)^2, prior N(0, 0.01)                Dyrek et al. 2024 Methods 1.2, second-order polynomial
  ldfree       u1, u2 free, Kipping (2013) q1, q2 U(0, 1)           Dyrek Methods 1.2 and Suppl. Inf. (ref. 45)
  orb_dyrek    a/R*, i, t0, P of Dyrek Suppl. Inf. Table 1 (Eureka!)
  r1wide       r1 U(5, 500)                                         the bound, not a stated choice
  dyrek_all    c2 + ldfree + orb_dyrek
  trim800      manual_clip [[None, 800]]                            Welbanks et al. 2024 record S5 ecf
  decor        + linear trace position and width terms              Welbanks record (ypos, ywidth)
  orb_welb     Welbanks record orbit with e 0.054, w -1.92 deg
  r1_15        r1 U(15, 100)                                        Welbanks record epf
  ld_orb       ldfree + orb_dyrek (pairs, to split dyrek_all)
  ld_c2        ldfree + c2
  welb_all     trim800 + decor + orb_welb + r1_15 (their limb darkening is ours to 0.013 in u1, u2: ld_check.log)

usage: python mcmc.py NPROC VARIANT [VARIANT ...]   (writes mcmc_<variant>.csv)
"""

import sys
from multiprocessing import Pool

import batman
import emcee
import numpy as np
import pandas as pd

from w107lib import CLIP, DYREK, HERE, OURS, WELBANKS, fit_channel, load

NWALK, NSTEP, NBURN, SEED = 50, 9000, 2000, 1234

VARIANTS = {
    "control": {},
    "c2": {"poly": 2},
    "ldfree": {"ld_free": True},
    "orb_dyrek": {"orb": DYREK},
    "r1wide": {"r1_bounds": (5.0, 500.0)},
    "dyrek_all": {"poly": 2, "ld_free": True, "orb": DYREK},
    "trim800": {"clip": 800},
    "decor": {"decor": True},
    "orb_welb": {"orb": WELBANKS},
    "r1_15": {"r1_bounds": (15.0, 100.0)},
    "ld_orb": {"ld_free": True, "orb": DYREK},
    "ld_c2": {"poly": 2, "ld_free": True},
    "welb_all": {"clip": 800, "decor": True, "orb": WELBANKS, "r1_bounds": (15.0, 100.0)},
}

DATA = load()


def one(args):
    ch, v = args
    opt = {"poly": 1, "ld_free": False, "orb": OURS, "r1_bounds": (5.0, 100.0), "clip": CLIP, "decor": False}
    opt.update(VARIANTS[v])
    d = DATA
    keep = np.logical_not(d["mask"][ch]) & np.isfinite(d["flux"][ch])
    keep[: opt["clip"]] = False
    t, f, e = d["time"][keep], d["flux"][ch][keep], d["err"][ch][keep]
    regs = [d[k][keep] for k in ("ypos", "ywidth")] if opt["decor"] else []
    ld = d["ld"][ch]
    orb = opt["orb"]
    t_r0 = d["time"][opt["clip"]]
    lsq = fit_channel(
        t,
        f,
        e,
        ld=ld,
        orb=orb,
        poly=opt["poly"],
        r1_bounds=opt["r1_bounds"],
        ld_free=opt["ld_free"],
        t_ramp0=t_r0,
        **({"ypos": regs[0], "ywidth": regs[1]} if regs else {}),
    )
    norm = np.median(f)
    f, e = f / norm, e / norm
    tp, tr = t - t.mean(), t - t_r0
    regs = [r - r.mean() for r in regs]
    params = batman.TransitParams()
    params.t0, params.per, params.rp, params.a, params.inc = orb["t0"], orb["per"], 0.143, orb["a"], orb["inc"]
    params.ecc, params.w, params.limb_dark, params.u = orb["ecc"], orb["w"], "quadratic", list(ld)
    bm = batman.TransitModel(params, t)
    npoly = opt["poly"] + 1
    names = (
        ["rp"]
        + [f"c{i}" for i in range(npoly)]
        + ["r0", "r1"]
        + (["q1", "q2"] if opt["ld_free"] else [])
        + [f"d{i}" for i in range(len(regs))]
        + ["scatter_mult"]
    )
    ix = {n: i for i, n in enumerate(names)}
    lo1, hi1 = opt["r1_bounds"]
    gauss = {
        "rp": (0.1462, 0.01),
        "c0": (1.0, 0.05),
        "c1": (0.0, 0.01),
        "c2": (0.0, 0.01),
        "d0": (0.0, 0.1),
        "d1": (0.0, 10.0),
        "scatter_mult": (1.1, 1.0),
    }

    def logp(p):
        if not (-0.05 < p[ix["r0"]] < 0.05 and lo1 < p[ix["r1"]] < hi1 and p[ix["scatter_mult"]] > 0):
            return -np.inf
        if opt["ld_free"] and not (0 < p[ix["q1"]] < 1 and 0 < p[ix["q2"]] < 1):
            return -np.inf
        lp = sum(-0.5 * ((p[ix[n]] - m) / s) ** 2 for n, (m, s) in gauss.items() if n in ix)
        params.rp = p[0]
        if opt["ld_free"]:
            sq = np.sqrt(p[ix["q1"]])
            params.u = [2 * sq * p[ix["q2"]], sq * (1 - 2 * p[ix["q2"]])]
        m = bm.light_curve(params) * np.polyval([p[ix[f"c{i}"]] for i in range(npoly)][::-1], tp)
        m = m * (1 + p[ix["r0"]] * np.exp(-p[ix["r1"]] * tr))
        for i, r in enumerate(regs):
            m = m * (1 + p[ix[f"d{i}"]] * r)
        sig = e * p[ix["scatter_mult"]]
        return lp - 0.5 * np.sum(((f - m) / sig) ** 2 + 2 * np.log(sig))

    x0 = np.array([lsq.get(n, lsq["scatter_mult"]) if n != "scatter_mult" else lsq["scatter_mult"] for n in names])
    x0[ix["r1"]] = np.clip(x0[ix["r1"]], lo1 + 0.05 * (hi1 - lo1), hi1 - 0.05 * (hi1 - lo1))
    if opt["ld_free"]:
        for q in ("q1", "q2"):
            x0[ix[q]] = np.clip(x0[ix[q]], 0.02, 0.98)
    rng = np.random.default_rng(SEED + ch)
    scale = np.abs(x0) * 1e-4 + 1e-6
    scale[ix["r1"]] = 0.02 * (hi1 - lo1)
    p0 = x0 + scale * rng.standard_normal((NWALK, len(x0)))
    p0[:, ix["r1"]] = np.clip(p0[:, ix["r1"]], lo1 + 0.01, hi1 - 0.01)
    if opt["ld_free"]:
        for q in ("q1", "q2"):
            p0[:, ix[q]] = np.clip(p0[:, ix[q]], 0.001, 0.999)
    s = emcee.EnsembleSampler(NWALK, len(x0), logp)
    s.random_state = np.random.RandomState(SEED + ch).get_state()
    s.run_mcmc(p0, NSTEP, progress=False)
    ch_s = s.get_chain(discard=NBURN, flat=True)
    tau = s.get_autocorr_time(discard=NBURN, tol=0)
    q = np.percentile(ch_s, [16, 50, 84], axis=0)
    rp16, rp50, rp84 = q[:, 0]
    out = {
        "ch": ch,
        "variant": v,
        "rp": rp50,
        "depth": rp50**2,
        "err": 2 * rp50 * 0.5 * (rp84 - rp16),
        "lsq_depth": lsq["depth"],
        "chain_over_tau_rp": (NSTEP - NBURN) / tau[0],
        "chain_over_tau_min": float(np.min((NSTEP - NBURN) / tau)),
        "n_points": len(t),
    }
    for n in names[1:]:
        out[n] = q[1, ix[n]]
    if opt["ld_free"]:
        sq = np.sqrt(ch_s[:, ix["q1"]])
        u1, u2 = 2 * sq * ch_s[:, ix["q2"]], sq * (1 - 2 * ch_s[:, ix["q2"]])
        out.update({"u1": np.median(u1), "u2": np.median(u2), "u1_fixed": ld[0], "u2_fixed": ld[1]})
    return out


def main() -> None:
    nproc = int(sys.argv[1])
    for v in sys.argv[2:]:
        with Pool(nproc) as pool:
            rows = pool.map(one, [(ch, v) for ch in range(DATA["flux"].shape[0])], chunksize=1)
        pd.DataFrame(rows).to_csv(HERE / f"mcmc_{v}.csv", index=False, float_format="%.8g")
        print(v, "done", flush=True)


if __name__ == "__main__":
    main()
