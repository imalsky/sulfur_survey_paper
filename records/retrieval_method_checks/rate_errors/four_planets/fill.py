"""Draws between the fit's nested points, for networks whose posterior sits where the nested points are sparse.

A chain samples q = prior x exp(BETA f), f the emulated ln L of planet.py (lowered where uncertain), in the run's own prior
transform. Solved exactly, the draws give the posterior with weights exp(ln L - BETA f), each network by itself. Network -1 is
a test: the fit's own network, whose shift must come out as 0.

    python scratch/rate_errors/fill.py draw CASE TAG N NETWORK ...    writes jobs_TAG.npz in the planet's folder, on CPU
    python scratch/rate_errors/fill.py read CASE TAG ...             the shifts from the draws of the TAGs
"""

import dataclasses
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, "scratch/rate_errors")
import planet as pl  # noqa: E402

BETA = 0.8  # q is a little wider than the emulated posterior
WALKERS, STEPS, BURN = 300, 2500, 800
DEX = np.log(10)


def pipeline(case, out):
    from retrieval_framework import config_schema as C
    from retrieval_framework.nautilus_report import config_from_json

    cfg = config_from_json(Path("output/survey", f"{case}_all_nautilus/config.json").resolve())
    cfg = dataclasses.replace(cfg, out_dir=out / "fill_cfg", obs_dir=Path("data/survey", Path(cfg.obs_dir).name).resolve(), cold_lanes=1)
    C.export_network(cfg)
    os.environ["VULCAN3_SOLVER"] = "fast"
    from retrieval_framework import pipeline as P

    return P.build_pipeline(cfg)


FIT = None  # the planet's fit, set on use


def solves(out, m):
    """All certified solves of network m: theta, mu, ln L, column."""
    got = []
    for j in sorted(out.glob("jobs_*.npz")):
        c = out / j.name.replace("jobs", "changed")
        if c.exists():
            job, g = np.load(j), np.load(c)
            h = np.flatnonzero((job["network"] == m) & g["ok"] & np.isfinite(g["ln_l"]))
            theta = job["theta"][h] if "theta" in job else FIT.theta[job["row"][h]]
            got.append((theta, g["mu"][h], g["ln_l"][h], g["y"][h]))
    return [np.concatenate(a) for a in zip(*got, strict=True)]


def chain(ln_q, u, rng):
    """Differential-evolution moves of two half ensembles; the kept states [n, dim] and the share accepted."""
    lq, keep, acc = ln_q(u), [], 0.0
    half, d = len(u) // 2, u.shape[1]
    for i in range(STEPS):
        for a, b in ((slice(0, half), slice(half, None)), (slice(half, None), slice(0, half))):
            other = u[b]
            p, q = rng.integers(len(other), size=(2, half))
            g = np.where(rng.random(half) < 0.1, 1.0, 2.38 / np.sqrt(2 * d) * rng.uniform(0.3, 1.2, half))
            new = u[a] + g[:, None] * (other[p] - other[q]) + rng.normal(0, 1e-3, (half, d))
            ln = ln_q(new)
            ok = np.log(rng.random(half)) < ln - lq[a]
            u[a], lq[a] = np.where(ok[:, None], new, u[a]), np.where(ok, ln, lq[a])
            acc += ok.mean() / 2 / STEPS
        if i >= BURN and i % 20 == 0:
            keep.append(u.copy())
    return np.array(keep), acc


def draw(case, tag, n, nets):
    import jax

    out = pl.HERE / case
    pipe = pipeline(case, out)
    to_theta = jax.jit(jax.vmap(pipe.theta_from_u))
    rng = np.random.default_rng(sum(map(ord, tag)))
    saved, mu = np.load(pl.ROWS / f"rows/{case}_f32.npz"), np.load(pl.ROWS / f"gpu/{case}/mu.npz")["mu"]
    base = pl.Regression(FIT.white(saved["theta"]), mu / FIT.sigma, lengths=(3.0, 6.0, 12.0), sizes=(1.0,), noises=(0.003, 0.03))
    post = np.load(Path("output/survey", f"{case}_all_nautilus/nautilus_posterior.npz"))
    top = FIT.log_l[FIT.fin].max() + 3.0
    old = np.load(pl.NETWORKS)
    chem = slice(0, FIT.names.index("Tint") + 1)
    new = {k: [] for k in ("network", "theta", "theta0", "y0", "ln_f", "f")}
    est = pl.estimate(FIT, pl.solved(pl.rounds(out, len(list(out.glob("changed_[0-9].npz"))))))
    for m in nets:
        if m >= 0:
            ths, mus, _, ys = solves(out, m)
            b, _ = base(FIT.white(ths))
            change = pl.Regression(FIT.white(ths), mus / FIT.sigma - b)
            at, w = est["weights"][m]
        else:
            ths, ys, at, w = saved["theta"], saved["Y"], np.arange(FIT.w.size), FIT.w

        def f(theta, m=m):
            x = FIT.white(theta)
            z, v = base(x)
            if m >= 0:
                dz, v = change(x)
                z = z + dz
            return np.minimum(FIT.log_like(z) - 0.5 * v, top)

        def ln_q(u, f=f):
            theta = np.asarray(to_theta(u))
            ln = BETA * f(theta)
            ln = np.where(np.asarray(pipe.tp_valid_batch(u)), ln, -np.inf) - np.logaddexp(0, u).sum(1) - np.logaddexp(0, -u).sum(1)
            return np.where(np.isfinite(ln), ln, -np.inf)

        start = np.asarray(post["u"][rng.choice(at, WALKERS, p=0.5 * w / w.sum() + 0.5 / w.size if m >= 0 else w)], float)
        start += rng.normal(0, 1e-2, start.shape)
        states, acc = chain(ln_q, start, rng)
        th = np.asarray(to_theta(states.reshape(-1, states.shape[2])))
        s = (th[:, FIT.names.index("s_o")] - th[:, FIT.names.index("c_o")]) / DEX
        halves = s.reshape(len(states), -1)
        s0 = FIT.w @ FIT.ratio["S/C"]
        k = len(states) // 2
        print(f"network {m:2d}: chain accepts {acc:.2f}; S/C shift of q {s.mean() - s0:+.3f} (halves {halves[:k].mean() - s0:+.3f} {halves[k:].mean() - s0:+.3f}), "
              f"sd {s.std():.3f}, fit's {np.sqrt(FIT.w @ (FIT.ratio['S/C'] - s0) ** 2):.3f}", flush=True)  # fmt: skip
        theta = th[rng.choice(len(th), n, replace=False)]
        near = ((FIT.white(theta)[:, None, chem] - FIT.white(ths)[None, :, chem]) ** 2).sum(2).argmin(1)
        ln_f = old["ln_f"][np.flatnonzero(old["kind"][:, 1] == m)[0]] if m >= 0 else np.zeros(old["ln_f"].shape[1])
        for name, v in zip(new, ([m] * n, theta, ths[near], ys[near].astype(float), [ln_f] * n, f(theta)), strict=True):
            new[name] += list(v)
    if new["network"]:
        np.savez(out / f"jobs_{tag}.npz", **{k: np.array(v) for k, v in new.items()})
        print(f"{tag}: {len(new['network'])} solves")


def read(case, tags, fit=None):
    """Per network: shift of S/C, error, effective draws, from each tag and from all, weighted by their effective draws."""
    global FIT
    FIT = fit or FIT
    out, res = pl.HERE / case, {}
    for tag in tags:
        job, g = np.load(out / f"jobs_{tag}.npz"), np.load(out / f"changed_{tag}.npz")
        for m in np.unique(job["network"]):
            h = np.flatnonzero(job["network"] == m)
            lw = np.where(g["ok"][h] & np.isfinite(g["ln_l"][h]), g["ln_l"][h], -np.inf) - BETA * job["f"][h]
            v = np.exp(lw - lw.max())
            v /= v.sum()
            one = {}
            col = {k: job["theta"][h][:, i] / DEX for i, k in enumerate(FIT.names)}
            ratio = {"S/C": col["s_o"] - col["c_o"], "S/O": col["s_o"], "C/O": col["c_o"], "S/H": col["lnZ"] + col["s_o"], "O/H": col["lnZ"]}
            for k, x in ratio.items():
                e = v @ x
                one[k] = (e - FIT.w @ FIT.ratio[k], np.sqrt(v**2 @ (x - e) ** 2))
            res.setdefault(int(m), []).append((1 / (v**2).sum(), len(h), g["ln_l"][h][g["ok"][h]].max(), one))
    both = {}
    for m, parts in res.items():
        n = np.array([p[0] for p in parts])
        both[m] = {k: (n @ [p[3][k][0] for p in parts] / n.sum(), np.sqrt((n**2) @ np.array([p[3][k][1] for p in parts]) ** 2) / n.sum()) for k in pl.RATIOS} | {"ess": n.sum()}
        z = [np.load(out / f"ln_z_{t}.npz")[str(m)] for t in tags if (out / f"ln_z_{t}.npz").exists()]
        both[m]["ln_z"] = np.log(np.mean(np.exp(z))) if z else np.nan
        print(f"  network {m:2d}: S/C shift {both[m]['S/C'][0]:+.3f} +- {both[m]['S/C'][1]:.3f}, effective draws {n.sum():.1f}; " + "; ".join(
            f"{p[3]['S/C'][0]:+.3f} +- {p[3]['S/C'][1]:.3f} ({p[0]:.1f} of {p[1]}, best ln L {p[2]:.1f})" for p in parts))
    return both


if __name__ == "__main__":
    FIT = pl.Fit(sys.argv[2])
    if sys.argv[1] == "draw":
        draw(sys.argv[2], sys.argv[3], int(sys.argv[4]), [int(m) for m in sys.argv[5:]])
    else:
        read(sys.argv[2], sys.argv[3:])
