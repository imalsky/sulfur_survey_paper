"""New chemistry solves for HAT-P-1b near the answer that the box loss (scratch/sum_test, both detectors) gives, by importance sampling.

    python scratch/early_solves/solves_box.py OUT N_ITER N_PER_ITER     from the vulcan-retrieval root, on one GPU

The method is pmc.py's (records/retrieval_method_checks/reweighting): Student-t components are fitted to the weighted points so
far, in the prior's normal coordinates; every new point gets its own chemistry from the run's warm solver, started from the
nearest saved column, and its own spectrum; the rounds are weighted together. ln R0 is integrated over on a grid, as are the
offsets. The proposal aims at strength 1. The first round also solves N_CHECK rows of the finished fit
again, from another row's column, to check against their saved ln L. Restarts from the files it finds.
"""

import dataclasses
import os
import sys
import time
from functools import partial
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C, constants
from retrieval_framework.nautilus_report import config_from_json
from scipy.special import gammaln, logsumexp, ndtr, ndtri

SURVEY = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
RUN, DATA = Path("output/survey/hatp1b_all_nautilus"), Path("data/survey/hatp1b").resolve()
ROWS, SPECTRA = SURVEY / "scratch/ld_shift/rows/hatp1b_f32.npz", SURVEY / "scratch/ld_shift/gpu/hatp1b/mu.npz"
CURVES = SURVEY / "scratch/sum_test"  # bins_hatp1b_*.npz: change of the depth, %, by bin
STRENGTHS = (0.0, 1.0, 1.2)
AIM = 1  # the strength the proposals are fitted to
N_COMP, DF, INFLATE, WIDE, FIT_ESS = 6, 6.0, 1.2, 0.1, 300  # pmc.py's, with fewer components for one target
X_MAX = 5.0
LANES, RT_CHUNK = int(os.environ.get("LANES", "142")), 8
N_CHECK = 10  # the trial checked 60
DLNR0 = 2e-3
GRID = np.linspace(-7, 7, 57)  # ln R0 nodes, in widths of its conditional


def log_t(x, m, c):
    d, ch = len(m), np.linalg.cholesky(c)
    r = (np.linalg.solve(ch, (x - m).T) ** 2).sum(0)
    return gammaln((DF + d) / 2) - gammaln(DF / 2) - 0.5 * d * np.log(DF * np.pi) - np.log(np.diag(ch)).sum() - 0.5 * (DF + d) * np.log1p(r / DF)


def temper(lw, ess):
    """Weights exp(b lw) with the largest b in (0, 1] that leaves ``ess`` effective points."""
    lo, hi = 0.0, 1.0
    for i in range(40):
        b = 1.0 if i == 0 else 0.5 * (lo + hi)
        w = np.exp(b * lw - logsumexp(b * lw))
        if 1 / (w**2).sum() >= ess:
            if b == 1.0:
                break
            lo = b
        else:
            hi = b
    return w


def fit(x, lw, rng):
    """Component weights, means and covariances fitted to weighted points, and one wide component."""
    w, d = temper(lw, FIT_ESS), x.shape[1]
    m = x[rng.choice(len(x), N_COMP, p=w, replace=False)]
    mean = w @ x
    c = np.stack([(w[:, None] * (x - mean)).T @ (x - mean) + 0.01 * np.eye(d)] * N_COMP)
    p = np.full(N_COMP, 1 / N_COMP)
    for _ in range(60):
        lr = np.stack([np.log(p[k]) + log_t(x, m[k], c[k]) for k in range(N_COMP)])
        r = np.exp(lr - logsumexp(lr, axis=0)) * w
        s = r.sum(1) + 1e-12
        m = r @ x / s[:, None]
        for k in range(N_COMP):  # a component with few points borrows the overall covariance
            y = x - m[k]
            n_k = s[k] ** 2 / (r[k] ** 2).sum()
            c[k] = ((r[k][:, None] * y).T @ y / s[k] * n_k + 2 * d * np.cov(x.T, aweights=w)) / (n_k + 2 * d) + 1e-3 * np.eye(d)
        p = np.maximum(s / s.sum(), 0.02) / np.maximum(s / s.sum(), 0.02).sum()
    v = temper(lw, 3 * FIT_ESS)
    mv = v @ x
    wide = 2.0 * ((v[:, None] * (x - mv)).T @ (x - mv)) + 0.05 * np.eye(d)
    return np.append(p * (1 - WIDE), WIDE), np.vstack([m, mv]), np.concatenate([INFLATE * c, wide[None]])


def draw(q, n, rng):
    """n points of a proposal inside |x| < X_MAX."""
    p, m, c = q
    out = []
    while sum(map(len, out)) < n:
        k = rng.choice(len(p), n, p=p)
        z = np.einsum("nij,nj->ni", np.linalg.cholesky(c)[k], rng.normal(size=(n, m.shape[1])))
        y = m[k] + z / np.sqrt(rng.chisquare(DF, n) / DF)[:, None]
        out.append(y[(np.abs(y) < X_MAX).all(1)])
    return np.concatenate(out)[:n]


def log_q(q, x):
    p, m, c = q
    return logsumexp(np.stack([np.log(p[k]) + log_t(x, m[k], c[k]) for k in range(len(p))]), axis=0)


def log_prior(x):
    return -0.5 * (x**2).sum(1) - 0.5 * x.shape[1] * np.log(2 * np.pi)


def shifted_depths(obs):
    """Observed depths [strength, bin] with the box loss of both detectors taken out."""
    change = np.zeros_like(obs["depth"])
    for det in ("NRS1", "NRS2"):
        use, c = obs["group"].astype(str) == det, np.load(CURVES / f"bins_hatp1b_{det.lower()}.npz")
        if not np.allclose(c["wl"], obs["wl"][use]):
            raise ValueError(f"{det}: the curve's bins are not the fit's")
        change[use] = c["change"][0, 0] / 100 * obs["depth"][use]
    return obs["depth"] + np.array(STRENGTHS)[:, None] * change


def report(name, lw, theta, names):
    """Effective points and the ratios' quantiles of one weighted set."""
    w = np.exp(lw - logsumexp(lw))
    ln = {k: theta[:, names.index(k)] / np.log(10) for k in ("lnZ", "c_o", "s_o")}
    text = []
    for q, v in (("S/C", ln["s_o"] - ln["c_o"]), ("S/O", ln["s_o"]), ("C/O", ln["c_o"]), ("O/H", ln["lnZ"] + 1)):
        i = np.argsort(v)
        a = np.interp((0.16, 0.5, 0.84), np.cumsum(w[i]) - w[i] / 2, v[i])
        text.append(f"{q} {w @ v:+.3f} [{a[0]:+.2f}, {a[1]:+.2f}, {a[2]:+.2f}]")
    print(f"   {name}: n {1 / (w**2).sum():.0f}, largest weight {w.max():.3f}; log10 x solar, mean [16, 50, 84 %]: " + "; ".join(text), flush=True)


def main():
    out, n_iter, n_per = Path(sys.argv[1]).resolve(), int(sys.argv[2]), int(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    obs, saved = dict(np.load(RUN / "observations.npz")), dict(np.load(ROWS))
    names, j0 = [str(k) for k in saved["names"]], [str(k) for k in saved["names"]].index("lnR0")
    free = [i for i in range(len(names)) if i != j0]
    cfg = dataclasses.replace(config_from_json(RUN / "config.json"), out_dir=out, obs_dir=DATA, cold_lanes=LANES, smc_rt_chunk=RT_CHUNK)
    C.export_network(cfg)
    os.environ["VULCAN3_SOLVER"] = "fast"
    import jax
    import jax.numpy as jnp
    from retrieval_framework import pipeline as P
    from retrieval_framework.anchors import Anchors
    from retrieval_framework.chunks import pad, verdict

    pipe = P.build_pipeline(cfg)
    if list(pipe.names) != names or not np.allclose(pipe.obs["wl"], obs["wl"], rtol=0, atol=1e-9):
        raise ValueError("the parameters or bins are not the finished fit's")
    pipe.set_observations(obs["depth"], obs["sigma"])
    nui = P.make_nuisance_marginal(cfg, pipe.groups, pipe.obs["group"], obs["correlation"])
    data, sig = jnp.asarray(shifted_depths(obs)), jnp.asarray(obs["sigma"])
    post = np.load(RUN / "nautilus_posterior.npz")
    lo, hi = post["prior_lo"][j0], post["prior_hi"][j0]
    print(f"ln R0 prior {lo:.3f} to {hi:.3f}", flush=True)

    def one(mu, h, r0, d):
        """ln of the likelihood averaged over the ln R0 prior, and the ln R0 step to its peak."""
        at = lambda s: mu * jnp.exp(2 * s) + h * s  # noqa: E731
        like = lambda s: nui.log_marginal(nui.stats(at(s), d, sig), sig)  # noqa: E731
        s = 0.0
        for _ in range(4):
            g, c = jax.grad(like)(s), jax.hessian(like)(s)
            s = s - g / jnp.where(c < 0, c, -1e8)
        width = 1 / jnp.sqrt(jnp.maximum(-jax.hessian(like)(s), 1.0))
        nodes = s + width * jnp.asarray(GRID)
        inside = (r0 + nodes >= lo) & (r0 + nodes <= hi)
        v = jnp.where(inside, jax.vmap(like)(nodes), -jnp.inf)
        return jax.scipy.special.logsumexp(v) + jnp.log(width * (GRID[1] - GRID[0]) / (hi - lo)), s

    marginal = jax.jit(jax.vmap(jax.vmap(one, (None, None, None, 0)), (0, 0, 0, None)))
    plain = jax.jit(jax.vmap(lambda m: nui.log_marginal(nui.stats(m, data[0], sig), sig)))

    def depths(y, t, b=64):
        n = len(t)
        idx = [np.minimum(np.arange(i, i + b), n - 1) for i in range(0, n, b)]
        return np.concatenate([np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(y[i], pipe.dtype), jnp.asarray(t[i])), float) for i in idx])[:n]

    k = int(pipe.n_chem_tp)
    anchors = Anchors(out / "anchors", k)
    z_old = 1 / (1 + np.exp(-saved["u"]))
    anchors._append(z_old[:, :k], saved["Y"], saved["refs"])
    n_old = len(z_old)
    first_new = len(anchors) - n_old  # the anchors a restart reloads come before the saved rows
    warm, cold = (pipe.fwd.rt.jit(pipe._make_batch_eval(m)) for m in ("warm", "cold"))
    blank = P._blank_state(pipe, n_per)

    x_old = np.clip(ndtri(z_old[:, free]), -X_MAX, X_MAX)
    mu_old = np.load(SPECTRA)
    good = np.isfinite(mu_old["mu"]).all(1)
    h_rows = mu_old["dmu"] - 2 * mu_old["mu"][mu_old["radius_row"]]
    h_old = h_rows[np.argmin(np.abs(np.arange(n_old)[:, None] - mu_old["radius_row"]), axis=1)]
    l_old, s_old = (np.asarray(a) for a in marginal(jnp.asarray(np.nan_to_num(mu_old["mu"])), jnp.asarray(np.nan_to_num(h_old)), jnp.asarray(saved["theta"][:, j0]), data))
    np.savez(out / "old.npz", x=x_old, l=np.where(good[:, None], l_old, -np.inf), theta=saved["theta"], iw=saved["iw"], names=names, lnz=497.88072)
    miss = np.abs(np.asarray(plain(jnp.asarray(np.nan_to_num(mu_old["mu"])))) - saved["log_l"])[good]
    print(f"finished fit's rows: {good.sum()}, ln L given back within {np.quantile(miss, 0.99):.1e} (99 %)", flush=True)
    with np.errstate(divide="ignore"):
        lw_old = np.log(saved["iw"])[:, None] + l_old - l_old[:, :1]
    lw_old = np.where(good[:, None] & np.isfinite(lw_old), lw_old, -np.inf)
    for i, s in enumerate(STRENGTHS):
        report(f"finished fit's rows, K = {s}", lw_old[:, i], saved["theta"], names)
    lw_fit = np.maximum(lw_old[:, AIM], lw_old[:, AIM].max() - 200)
    # ln R0's best value as a linear function of the other coordinates
    a = np.hstack([np.ones((n_old, 1)), x_old])
    s = a * temper(lw_fit, 600)[:, None]
    coef = np.linalg.solve(s.T @ a + 1e-9 * np.eye(a.shape[1]), s.T @ (saved["theta"][:, j0] + s_old[:, AIM]))

    def solve(x, check):
        """Solve points x and, in the last rows, the finished fit's rows ``check`` from another row's column."""
        z = np.empty((n_per, len(names)))
        z[: len(x), free] = ndtr(x)
        z[: len(x), j0] = np.clip((np.hstack([np.ones((len(x), 1)), x]) @ coef - lo) / (hi - lo), 1e-6, 1 - 1e-6)
        z[len(x) :] = z_old[check]
        zc, u, tp_in, act = pad(pipe, z, n_per)
        idx, _, _ = anchors.nearest_physical(zc[:, :k], partial(pipe.warm_start_ok_batch, u), constants.WARM_START_TRIES, np.asarray(act))
        if len(check):
            idx[len(x) :] = anchors.nearest(z_old[check][:, :k], 2)[0][:, 1]
        yw, rw = anchors.columns(idx)
        got = warm(u, jnp.asarray(yw, pipe.dtype), jnp.asarray(rw, pipe.dtype), act)
        frozen = act & (got[3].reason == constants.TERM_DT_MIN_FROZEN)
        if int(frozen.sum()):
            got = P.take_rows(frozen, got, cold(u, *blank, frozen))
        ln_l, acc, rej = verdict(pipe, zc, n_per, tp_in, got[0], got[3])
        ok = np.logical_not(rej.dead)
        y, refs = np.asarray(got[1], np.float64)[ok], np.asarray(got[2], np.float64)[ok]
        anchors.add(zc[ok][:, :k], y, refs)
        th = np.asarray(pipe.theta_batch(u), float).copy()
        t = th[ok].copy()
        for i in range(2):  # the second pass at the first's best ln R0, where the expansion in it holds
            mu = depths(y, t)
            up = t.copy()
            up[:, j0] += DLNR0
            h = (depths(y, up) - mu * np.exp(2 * DLNR0)) / DLNR0
            l_k, step = (np.asarray(v) for v in marginal(jnp.asarray(mu), jnp.asarray(h), jnp.asarray(t[:, j0]), data))
            if i == 0:
                t[:, j0] += np.where(np.isfinite(step[:, AIM]), np.clip(step[:, AIM], -0.05, 0.05), 0)
        th[ok] = t
        full = lambda v, fill: np.concatenate([np.full((n_per, *v.shape[1:]), fill)])  # noqa: E731
        res = {"l": full(l_k, -np.inf), "mu": full(mu, np.nan), "h": full(h, np.nan)}
        res["l"][ok], res["mu"][ok], res["h"][ok] = np.nan_to_num(l_k, nan=-np.inf), mu, h
        print(f"   steps mean {acc.mean():.0f}, tp out {int(rej.tp_out.sum())}, capped {int(rej.exhausted.sum())}, last ln R0 step at most {np.abs(step[:, AIM]).max():.1e}", flush=True)
        return th, ok, ln_l, res

    done, x_all, lw_all = [], x_old, lw_fit
    for it in range(n_iter):
        path, rng = out / f"it{it}.npz", np.random.default_rng(200 + it)
        if not path.exists():
            t0 = time.time()
            q = fit(x_all, lw_all, rng)
            check = rng.choice(n_old, N_CHECK, p=saved["iw"] / saved["iw"].sum(), replace=False) if it == 0 else np.empty(0, int)
            x = draw(q, n_per - len(check), rng)
            th, ok, ln_l, res = solve(x, check)
            n = len(x)
            np.savez(path, x=x, theta=th[:n], ok=ok[:n], p=q[0], m=q[1], c=q[2], **{a: v[:n] for a, v in res.items()})
            print(f"round {it}: {ok[:n].sum()} of {n} certified, {time.time() - t0:.0f} s", flush=True)
            if len(check):
                d = ln_l[n:] - saved["log_l"][check]
                np.savez(out / "check.npz", row=check, ok=ok[n:], ln_l=ln_l[n:], old=saved["log_l"][check])
                print(f"check rows: {ok[n:].sum()} of {len(check)} certified; |ln L new - saved| median {np.median(np.abs(d[ok[n:]])):.3f}, 90 % {np.quantile(np.abs(d[ok[n:]]), 0.9):.3f}, largest {np.abs(d[ok[n:]]).max():.2f}", flush=True)
        done.append(dict(np.load(path)))
        x_new = np.concatenate([i["x"] for i in done])
        n = np.array([len(i["x"]) for i in done])
        lq = logsumexp(np.stack([np.log(a / n.sum()) + log_q((i["p"], i["m"], i["c"]), x_new) for a, i in zip(n, done, strict=True)]), axis=0)
        lw = (log_prior(x_new) - lq)[:, None] + np.concatenate([i["l"] for i in done])
        th = np.concatenate([i["theta"] for i in done])
        for i, s in enumerate(STRENGTHS):
            report(f"new solves of rounds 0-{it}, K = {s}", lw[:, i], th, names)
        x_all, lw_all = x_new, np.maximum(lw[:, AIM], lw[:, AIM].max() - 200)


if __name__ == "__main__":
    main()
