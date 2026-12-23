"""Fresh samples of a planet's posterior with and without spots, by adaptive importance sampling with new chemistry.

    python pmc.py NAME[+NAME] RUN_COPY N_ITER N_PER_ITER      from the vulcan-retrieval root, on a GPU

RUN_COPY is the run's folder: its own vulcan_cfg.yaml is the chemistry, not the case's file, which may have changed since.

For a planet whose saved rows do not reach where spots move the fit. The target is the even mixture of the posteriors under
every spot prior of spotprior.py and without spots, over all parameters but lnR0, which is integrated over with the offsets. A
proposal (Student-t components fitted to the weighted points so far) is drawn in the prior's normal coordinates, every point
gets its own certified chemistry (the run's own warm batches, started from the nearest saved column) and exactly mixed
spectrum, and all iterations are weighted together by the mixture of their proposals. Writes pmc/<key>/it<k>.npz and prints each
case's quantiles after every iteration; restarts from the files it finds.
"""
import json
import os
import sys
import time
from argparse import Namespace
from dataclasses import fields
from pathlib import Path

import numpy as np
import spotcube
import spotprior as Q
import spots as S
from hfit import conditional
from scipy.special import gammaln, logsumexp, ndtr, ndtri

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "exact"))
from exact_spectra import DLNR0, write_bins  # noqa: E402

N_COMP, DF, INFLATE, WIDE, FIT_ESS = 8, 6.0, 1.3, 0.1, 400  # components, their degrees of freedom, covariance factor, share of the wide component, effective points of a fit
LANES, X_MAX, RT_CHUNK = int(os.environ.get("LANES", "142")), 5.0, 8  # the card holds 142 lanes with room for the spectra


def log_t(x, m, c):
    """Return the multivariate Student-t ln density of points x."""
    d, ch = len(m), np.linalg.cholesky(c)
    r = (np.linalg.solve(ch, (x - m).T) ** 2).sum(0)
    return gammaln((DF + d) / 2) - gammaln(DF / 2) - 0.5 * d * np.log(DF * np.pi) - np.log(np.diag(ch)).sum() - 0.5 * (DF + d) * np.log1p(r / DF)


def temper(lw, ess):
    """Return weights exp(b lw) with the largest b in (0, 1] that leaves ``ess`` effective points."""
    lo, hi = 0.0, 1.0
    for _ in range(40):
        b = hi if _ == 0 else 0.5 * (lo + hi)
        w = np.exp(b * lw - logsumexp(b * lw))
        if 1 / (w**2).sum() >= ess:
            if b == 1.0:
                break
            lo = b
        else:
            hi = b
    return w


def fit(x, lw, rng):
    """Return a proposal: component weights, means and covariances fitted to weighted points, and one wide component."""
    w, d = temper(lw, FIT_ESS), x.shape[1]
    m = x[rng.choice(len(x), N_COMP, p=w, replace=False)]
    mean = w @ x
    c = np.stack([(w[:, None] * (x - mean)).T @ (x - mean) + 0.01 * np.eye(d)] * N_COMP)
    p = np.full(N_COMP, 1 / N_COMP)
    for _ in range(60):
        lr = np.stack([np.log(p[k]) + log_t(x, m[k], c[k]) for k in range(N_COMP)])
        r = np.exp(lr - logsumexp(lr, axis=0)) * w
        s = r.sum(1) + 1e-12
        p = s / s.sum()
        m = r @ x / s[:, None]
        # a component with few points borrows the overall covariance
        for k in range(N_COMP):
            y = x - m[k]
            n_k = s[k] ** 2 / (r[k] ** 2).sum()
            c[k] = ((r[k][:, None] * y).T @ y / s[k] * n_k + 2 * d * np.cov(x.T, aweights=w)) / (n_k + 2 * d) + 1e-3 * np.eye(d)
        p = np.maximum(p, 0.02) / np.maximum(p, 0.02).sum()
    v = temper(lw, 3 * FIT_ESS)
    mv = v @ x
    wide = 2.0 * ((v[:, None] * (x - mv)).T @ (x - mv)) + 0.05 * np.eye(d)
    return np.append(p * (1 - WIDE), WIDE), np.vstack([m, mv]), np.concatenate([INFLATE * c, wide[None]])


def draw(q, n, rng):
    """Draw n points inside the box |x| < X_MAX from a proposal."""
    p, m, c = q
    out = []
    while sum(map(len, out)) < n:
        k = rng.choice(len(p), n, p=p)
        z = np.einsum("nij,nj->ni", np.linalg.cholesky(c)[k], rng.normal(size=(n, m.shape[1])))
        y = m[k] + z / np.sqrt(rng.chisquare(DF, n) / DF)[:, None]
        out.append(y[(np.abs(y) < X_MAX).all(1)])
    return np.concatenate(out)[:n]


def log_q(q, x):
    """Return a proposal's ln density."""
    p, m, c = q
    return logsumexp(np.stack([np.log(p[k]) + log_t(x, m[k], c[k]) for k in range(len(p))]), axis=0)


def margins(cube, base, f, temps, visits, key, teff):
    """Return {case: ln likelihood with the spots integrated over that prior} per point."""
    out = {"no spots": base}
    for lab, lp in Q.priors(key, f, visits, temps, teff).items():
        out[lab] = logsumexp(cube.astype(float) + lp[..., None], axis=tuple(range(cube.ndim - 1)))
    return out


def report(cases, lp, names, theta):
    """Print each case's effective points and quantiles."""
    lz0 = logsumexp(lp + cases["no spots"])
    for lab, m in cases.items():
        lw = lp + m
        w = np.exp(lw - logsumexp(lw))
        q = {k: Q.quant(g(theta[:, names.index(n)]), w) for k, (n, g) in Q.VALUE.items()}
        q["Tirr"] = Q.quant(theta[:, names.index("Tirr")], w)
        print(f"  {lab:58s} ln B {logsumexp(lw) - lz0:+6.2f} ESS {1 / (w**2).sum():5.0f}  " + "; ".join(f"{k} {v[1]:.3g} [{v[0]:.3g}, {v[2]:.3g}]" for k, v in q.items()), flush=True)


def main():
    name, copy, n_iter, n_per = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    parts, key = name.split("+"), name.split("_")[0]
    out = HERE / "pmc" / os.environ.get("TAG", key)
    out.mkdir(parents=True, exist_ok=True)
    run, old = spotcube.load(name, Namespace(data=None, add=[], soss=False))
    c = np.load(HERE / "runs" / parts[-1] / "cube.npz")
    f, temps, visits, teff = c["f"], c["temps"], [str(v) for v in c["visits"]], float(c["teff"])
    rows = [np.load(HERE / "runs" / p / "rows.npz") for p in parts]
    u = np.concatenate([r["u"] for r in rows])
    j0 = run.names.index("lnR0")
    free = [i for i in range(len(run.names)) if i != j0]
    x0 = np.clip(ndtri(1 / (1 + np.exp(-u[:, free]))), -X_MAX, X_MAX)
    with np.errstate(divide="ignore"):
        m0 = margins(c["logl"], c["base"], f, temps, visits, key, teff)
        lw0 = np.stack([np.log(run.iw) + m - old for m in m0.values()])
    lw0 = np.where(np.isfinite(lw0), lw0, -np.inf)
    lw0 = logsumexp(lw0 - logsumexp(lw0, axis=1, keepdims=True), axis=0)
    lw0 = np.maximum(lw0, lw0.max() - 200)
    # lnR0's conditional centre as a linear function of the other coordinates
    _, dx, _, _ = conditional(run)
    a = np.hstack([np.ones((len(x0), 1)), x0])
    s = a * temper(lw0, 1000)[:, None]
    coef = np.linalg.solve(s.T @ a + 1e-9 * np.eye(a.shape[1]), s.T @ (run.th[:, j0] + dx))

    d = json.loads((HERE / "runs" / parts[0] / "config.nas.json").read_text())
    from retrieval_framework import config_schema as C

    kw = {k: tuple(v) if isinstance(v, list) else v for k, v in d.items() if k in {g.name for g in fields(C.Config)}}
    kw.update(out_dir=out, obs_dir=write_bins(parts[0], d), cold_lanes=LANES, smc_rt_chunk=RT_CHUNK, vulcan_cfg_name=str(copy / "vulcan_cfg.yaml"))
    cfg = C.Config(**kw)
    C.export_network(cfg)
    import jax.numpy as jnp
    from retrieval_framework import pipeline as P, stellar
    from retrieval_framework.anchors import Anchors
    from retrieval_framework.run_nautilus import make_loglike

    pipe = P.build_pipeline(cfg)
    pipe.set_observations(run.obs["depth"], run.obs["sigma"])  # its own ln L only certifies; the cube's is the target
    span, lo = np.polyfit(1 / (1 + np.exp(-u[:, j0])), np.concatenate([r["theta"] for r in rows])[:, j0], 1)  # lnR0's uniform prior
    k = int(pipe.n_chem_tp)
    anchors = Anchors(out / "anchors", k)
    for r in rows:
        anchors._append(1 / (1 + np.exp(-r["u"][:, :k])), r["Y"], r["refs"])
    tally = {}
    loglike = make_loglike(pipe, n_per, tally, anchors, batch_log=out / "batches.jsonl")
    grid = stellar.load_grid(stellar.grid_path())
    log_s = S.bin_log_s(grid, run.obs, S.HOSTS[key][1])

    def depths(y, t, b=64):
        n = len(t)
        idx = [np.minimum(np.arange(i, i + b), n - 1) for i in range(0, n, b)]
        return np.concatenate([np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(y[i]), jnp.asarray(t[i])), float) for i in idx])[:n]

    def solve(x):
        """Return theta, whether each point is certified, and its cube and spot-free ln likelihood."""
        z = np.empty((len(x), len(run.names)))
        z[:, free] = ndtr(x)
        z[:, j0] = np.clip((np.hstack([np.ones((len(x), 1)), x]) @ coef - lo) / span, 1e-6, 1 - 1e-6)
        n0 = len(anchors.parts)
        ok = np.isfinite(loglike(z))
        y = np.concatenate(anchors.parts[n0:])
        if len(y) != ok.sum():
            raise RuntimeError(f"{ok.sum()} certified points but {len(y)} new columns")
        th = np.array(pipe.theta_batch(jnp.asarray(np.log(z) - np.log1p(-z))), float)
        t = th[ok].copy()
        r = S.Run.__new__(S.Run)
        r.__dict__ |= {k: getattr(run, k) for k in ("obs", "d", "sig", "g", "groups", "ref", "visits", "key", "names")}
        for _ in range(2):  # the second pass at the first's best lnR0, where the likelihood's expansion holds
            r.mu = depths(y, t)
            up = t.copy()
            up[:, j0] += DLNR0
            r.h = (depths(y, up) - r.mu) / DLNR0 - 2 * r.mu
            r.iw = np.full(len(t), 1 / len(t))
            step = conditional(r)[1]
            if _ == 0:
                t[:, j0] += np.where(np.isfinite(step), step, 0)
        th[ok] = t
        cube = np.full((*c["logl"].shape[:-1], len(x)), -np.inf, np.float32)
        cube[..., ok], v = spotcube.cube(r, f, temps, teff, grid, log_s)
        assert list(v) == visits
        base = np.full(len(x), -np.inf)
        base[ok] = r.fixed(np.ones(len(r.d)))
        return th, ok, np.nan_to_num(cube, nan=-np.inf), np.nan_to_num(base, nan=-np.inf), float(np.abs(step).max())

    done, x_all, lw_fit = [], x0, lw0
    for it in range(n_iter):
        path, rng = out / f"it{it}.npz", np.random.default_rng(100 + it)
        if not path.exists():
            t0 = time.time()
            q = fit(x_all, lw_fit, rng)
            x = draw(q, n_per, rng)
            th, ok, cube, base, step = solve(x)
            with path.open("wb") as fh:
                np.savez(fh, x=x, theta=th, ok=ok, cube=cube, base=base, p=q[0], m=q[1], c=q[2])
            print(f"iteration {it}: {ok.sum()}/{len(x)} certified, {time.time() - t0:.0f} s, last lnR0 step at most {step:.1e}", flush=True)
        done.append(dict(np.load(path)))
        x_all = np.concatenate([i["x"] for i in done])
        n = np.array([len(i["x"]) for i in done])
        lq = logsumexp(np.stack([np.log(a / n.sum()) + log_q((i["p"], i["m"], i["c"]), x_all) for a, i in zip(n, done)]), axis=0)
        lp = -0.5 * (x_all**2).sum(1) - 0.5 * x_all.shape[1] * np.log(2 * np.pi) - lq
        cases = margins(np.concatenate([i["cube"] for i in done], axis=-1), np.concatenate([i["base"] for i in done]), f, temps, visits, key, teff)
        report(cases, lp, run.names, np.concatenate([i["theta"] for i in done]))
        with np.errstate(divide="ignore", invalid="ignore"):
            lw_fit = np.stack([lp + m for m in cases.values()])
            lw_fit = logsumexp(lw_fit - logsumexp(lw_fit, axis=1, keepdims=True), axis=0)
        lw_fit = np.maximum(np.where(np.isfinite(lw_fit), lw_fit, -np.inf), lw_fit.max() - 200)


if __name__ == "__main__":
    main()
