"""Posterior depth error with limb darkening fixed (our fit) and free (Xue et al. 2024: Kipping q1, q2), on our
published-grid light curves of channels 0, 12 and 24, since the least-squares free-LD fits put q2 on its 0 bound.

Model and priors as Eureka! 1.4 Stage 5 with our clip and orbit: rp, c0, c1, scatter_mult free (errors times
scatter_mult); q1, q2 uniform on [0, 1] when free. emcee, 32 walkers, 5000 steps, 2000 burned, seed 1234.
Error as compare.py reads it: half the 16th-84th range of rp, times 2 rp. Writes ld_posterior.log beside this file.

usage: python -E -s ld_posterior.py [all]   ('all': every channel, 8 processes, ld_posterior_all.log)
"""

import sys
from multiprocessing import Pool
from pathlib import Path

import emcee
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

HERE = Path(__file__).resolve().parent
ALL = sys.argv[1:] == ["all"]
CHANNELS = list(range(25)) if ALL else [0, 12, 24]
NWALK, NSTEP, NBURN = 32, 5000, 2000


def run(job):
    ch, free = job
    lc = fl.load()
    f = fl.Fitter(lc, ch)
    start = f.fit(fit_q=free)
    names = ["rp", "c0", "c1", "sm"] + (["q1", "q2"] if free else [])

    def logp(x):
        v = dict(zip(names, x))
        if v["sm"] <= 0 or not 0.05 < v["rp"] < 0.2:
            return -np.inf
        if free and not (0 < v["q1"] < 1 and 0 < v["q2"] < 1):
            return -np.inf
        s = f.e * v["sm"]
        r = (f.f - f.model(v)) / s
        return -0.5 * np.sum(r**2) - np.sum(np.log(s))

    x0 = [start["rp"], start["c0"], start["c1"], start["scatter_mult"]]
    if free:
        x0 += [max(start["q1"], 0.01), min(max(start["q2"], 0.05), 0.95)]
    rng = np.random.default_rng(1234)
    scale = np.array([1e-4, 1e-5, 1e-4, 1e-2] + ([1e-2, 1e-2] if free else []))
    p0 = np.array(x0) + scale * rng.standard_normal((NWALK, len(x0)))
    if free:
        p0[:, 4:] = np.clip(p0[:, 4:], 1e-3, 1 - 1e-3)
    sampler = emcee.EnsembleSampler(NWALK, len(x0), logp)
    np.random.seed(1234)
    sampler.run_mcmc(p0, NSTEP, progress=False)
    chain = sampler.get_chain(discard=NBURN, flat=True)
    p16, p50, p84 = np.percentile(chain[:, 0], [16, 50, 84])
    try:
        tau = float(np.max(sampler.get_autocorr_time(discard=NBURN, quiet=True)))
    except Exception:  # noqa: BLE001
        tau = float("nan")
    out = {
        "ch": ch,
        "free": free,
        "rp": p50,
        "e_ppm": 2 * p50 * 0.5 * (p84 - p16) * 1e6,
        "lsq_e_ppm": 2 * start["rp"] * start["rp_err"] * 1e6,
        "sm": float(np.median(chain[:, 3])),
        "chain_over_tau": (NSTEP - NBURN) / tau,
    }
    if free:
        out["q1"] = np.percentile(chain[:, 4], [16, 50, 84]).tolist()
        out["q2"] = np.percentile(chain[:, 5], [16, 50, 84]).tolist()
    return out


def main():
    jobs = [(ch, free) for ch in CHANNELS for free in (False, True)]
    with Pool(8 if ALL else 4) as pool:
        res = pool.map(run, jobs)
    prod = fl.production()
    _, _, e_pub = fl.reference()
    lines = []
    for ch in CHANNELS:
        a = next(r for r in res if r["ch"] == ch and not r["free"])
        b = next(r for r in res if r["ch"] == ch and r["free"])
        lines.append(
            f"ch {ch}: production {prod.loc[ch, 'e_ppm']:.2f} ppm, published {e_pub[ch]:.2f}; emcee fixed LD "
            f"{a['e_ppm']:.2f} (lsq {a['lsq_e_ppm']:.2f}, chain/tau {a['chain_over_tau']:.0f}), free LD {b['e_ppm']:.2f} "
            f"(lsq {b['lsq_e_ppm']:.2f}, chain/tau {b['chain_over_tau']:.0f}); free/fixed {b['e_ppm'] / a['e_ppm']:.3f}; "
            f"ratio to published: fixed {a['e_ppm'] / e_pub[ch]:.3f}, free {b['e_ppm'] / e_pub[ch]:.3f}; "
            f"free-LD rp shift {(b['rp'] ** 2 - a['rp'] ** 2) * 1e6:+.1f} ppm; q1 {np.round(b['q1'], 3).tolist()} "
            f"q2 {np.round(b['q2'], 3).tolist()}"
        )
    (HERE / ("ld_posterior_all.log" if ALL else "ld_posterior.log")).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
