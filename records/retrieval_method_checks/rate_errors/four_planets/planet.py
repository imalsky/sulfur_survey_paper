"""One planet's S/C under the 12 random networks: the estimate from all solved rounds, and the draws of the next round.

The draws of a round are picked, with replacement, from the fit's own nested points with known probabilities q_r; each
different point is solved once and counted as often as it was picked. The posterior under network m is the
importance-weighted sum with weight (prior volume) L_m / sum_r n_r q_r, as in final.py. Round 0 draws from the fit's
posterior. Later rounds draw from an emulated posterior: the spectrum under the fit's network, from its saved rows, plus
a kernel regression of the change of spectrum on the solved draws, with ln L lowered where the regression is uncertain.

    python scratch/rate_errors/planet.py CASE OUT ROUND N     writes OUT/jobs_ROUND.npz, on CPU, from the checkout
"""

import sys
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np

jax.config.update("jax_enable_x64", True)
from retrieval_framework.nautilus_report import config_from_json  # noqa: E402
from retrieval_framework.nuisance import make_nuisance_marginal  # noqa: E402

HERE = Path("scratch/rate_errors/out/rate_errors")
ROWS = Path.cwd().parent / "sulfur_survey_paper/scratch/ld_shift"  # saved columns and spectra of each final fit
NETWORKS = HERE / "w39b3/jobs_network.npz"  # the 12 random networks, shared by every planet
MIN_POINTS = 100  # effective points of a proposal; it is tempered toward the fit's posterior until it has them
SETTLED_DRAWS, SETTLED_ERROR = 10.0, 0.10  # a shift is settled at this many effective draws and this error, dex
FLOOR = 0.1  # share of every later round drawn from the fit's own posterior
N_CHECK = 24  # draws of round 0 solved with the rates unchanged
RATIOS = ("S/C", "S/O", "C/O", "S/H", "O/H")


class Fit:
    """A final fit: its nested points, weights and likelihood function."""

    def __init__(self, case):
        run = Path("output/survey", f"{case}_all_nautilus")
        post, obs = np.load(run / "nautilus_posterior.npz"), np.load(run / "observations.npz")
        self.names, self.theta, self.log_l = [str(n) for n in post["param_names"]], post["theta"], post["log_l"]
        self.fin = np.isfinite(post["log_l"])
        self.log_v = np.where(self.fin, post["log_w"] - np.where(self.fin, post["log_l"], 0.0), -np.inf)
        w = np.where(self.fin, np.exp(post["log_w"] - post["log_w"][self.fin].max()), 0.0)
        self.w = w / w.sum()
        self.mean = self.w @ self.theta
        self.sd = np.sqrt(self.w @ (self.theta - self.mean) ** 2)
        col = {n: self.theta[:, k] / np.log(10) for k, n in enumerate(self.names)}
        self.ratio = {
            "S/C": col["s_o"] - col["c_o"], "S/O": col["s_o"], "C/O": col["c_o"], "S/H": col["lnZ"] + col["s_o"], "O/H": col["lnZ"],
        }  # fmt: skip
        group = [str(g) for g in obs["group"]]
        depth, sigma = jnp.asarray(obs["depth"]), jnp.asarray(obs["sigma"])
        cfg = config_from_json(run / "config.json")
        nui = make_nuisance_marginal(cfg, list(dict.fromkeys(group)), group, obs["correlation"])
        self.sigma = np.asarray(sigma)
        self.like = jax.jit(jax.vmap(lambda mu: nui.log_marginal(nui.stats(mu, depth, sigma), sigma)))

    def white(self, theta):
        return (theta - self.mean) / self.sd

    def log_like(self, z):
        """Ln L of spectra given in units of sigma."""
        return np.concatenate([np.asarray(self.like(jnp.asarray(z[a : a + 5000] * self.sigma))) for a in range(0, len(z), 5000)])


def rounds(out, n_rounds):
    return [(dict(np.load(out / f"jobs_{r}.npz")), dict(np.load(out / f"changed_{r}.npz"))) for r in range(n_rounds)]


def solved(got):
    """Per network: the points picked in every round (repeats kept), their exact ln L, and sum_r n_r q_r on all points."""
    res = []
    for m in range(12):
        at, ln_l, dens = [], [], 0.0
        for job, g in got:
            h = np.flatnonzero(job["network"] == m)
            at.append(np.repeat(job["row"][h], job["times"][h]))
            ln_l.append(np.repeat(np.where(g["ok"][h] & np.isfinite(g["ln_l"][h]), g["ln_l"][h], -np.inf), job["times"][h]))
            dens = dens + job["times"][h].sum() * job["density"][m]
        res.append((np.concatenate(at), np.concatenate(ln_l), dens))
    return res


def estimate(fit, res):
    """Shift, sampling error, effective draws and ln evidence of each network, for every ratio.

    The same draws also give the fit's own mean, which is known from all of its points. Its miss on these draws, times the
    slope that makes the error least, is taken off the shift ("plain" is the shift without that).
    """
    out = {"ess": [], "ln_z": [], "best": [], "weights": []} | {k: [] for k in RATIOS} | {k + " err": [] for k in RATIOS} | {k + " plain": [] for k in RATIOS}
    for at, ln_l, dens in res:
        lv = fit.log_v[at] + ln_l - np.log(dens[at])
        v = np.exp(lv - lv.max())
        v /= v.sum()
        out["weights"].append((at, v))
        lv0 = fit.log_v[at] + fit.log_l[at] - np.log(dens[at])
        v0 = np.exp(lv0 - lv0.max())
        v0 /= v0.sum()
        by_row, by_row0 = np.zeros(fit.w.size), np.zeros(fit.w.size)
        np.add.at(by_row, at, v)
        np.add.at(by_row0, at, v0)
        out["ess"].append(1 / (by_row**2).sum())  # repeats of one point count once
        out["ln_z"].append(np.log(np.sum(fit.w[at] * np.exp(ln_l - fit.log_l[at]) / dens[at])))
        out["best"].append(ln_l.max())
        for k in RATIOS:
            s = fit.ratio[k]
            e, e0 = v @ s[at], v0 @ s[at]
            a, b = by_row * (s - e), by_row0 * (s - e0)
            slope = (a @ b) / (b @ b)
            out[k + " plain"].append(e - fit.w @ s)
            out[k].append(e - fit.w @ s - slope * (e0 - fit.w @ s))
            out[k + " err"].append(np.sqrt(((a - slope * b) ** 2).sum()))
    return {k: v if k == "weights" else np.array(v) for k, v in out.items()}


def directions(x, z, ridge=1.0):
    """The parameters' directions, each scaled by how many sigma it moves the spectrum."""
    a = np.column_stack([np.ones(len(x)), x])
    b = np.linalg.solve(a.T @ a + ridge * np.diag([0] + [1] * x.shape[1]), a.T @ z)[1:]
    u, d, _ = np.linalg.svd(b, full_matrices=False)
    return u * d


class Regression:
    """Kernel regression (constant, linear and Gaussian terms) in the directions above, set by its leave-one-out error."""

    def __init__(self, x, z, lengths=(1.5, 3.0, 6.0, 12.0), sizes=(0.1, 1.0, 10.0), noises=(0.003, 0.03, 0.3, 1.0, 3.0)):
        self.c = directions(x, z)
        self.t, self.err = x @ self.c, np.inf
        for length in lengths:
            for size in sizes:
                val, vec = np.linalg.eigh(self.kernel(self.t, self.t, length, size))
                proj = vec.T @ z
                for noise in noises:
                    d = 1 / (np.maximum(val, 0.0) + noise)
                    diag = (vec**2) @ d
                    alpha = vec @ (d[:, None] * proj)
                    miss = alpha / diag[:, None]  # truth minus the prediction without that draw
                    err = np.sqrt(np.median((miss**2).sum(1)))
                    if err < self.err:
                        self.err, self.set, self.alpha, self.inv, self.loo = err, (length, size, noise), alpha, (vec * d) @ vec.T, z - miss
                        self.scale = np.median((miss**2).sum(1) * diag)

    @staticmethod
    def kernel(a, b, length, size):
        d2 = np.maximum((a**2).sum(1)[:, None] + (b**2).sum(1) - 2 * a @ b.T, 0.0)
        return 1e4 + a @ b.T + size * length**2 * np.exp(-0.5 * d2 / length**2)

    def __call__(self, x):
        """The spectrum at x, and the expected squared length of its error, both in sigma."""
        z, v = [], []
        length, size, noise = self.set
        for a in range(0, len(x), 4000):
            p = x[a : a + 4000] @ self.c
            k = self.kernel(p, self.t, length, size)
            z.append(k @ self.alpha)
            v.append(self.scale * (1e4 + (p**2).sum(1) + size * length**2 - ((k @ self.inv) * k).sum(1) + noise))
        return np.concatenate(z), np.concatenate(v)


def propose(fit, case, got):
    """Densities [12, points] of the next round."""
    saved, mu = np.load(ROWS / f"rows/{case}_f32.npz"), np.load(ROWS / f"gpu/{case}/mu.npz")["mu"]
    if not np.array_equal(saved["theta"], fit.theta[saved["row"]]):
        raise RuntimeError(f"{case}: the saved rows are not points of the final fit")
    base = Regression(fit.white(saved["theta"]), mu / fit.sigma, lengths=(3.0, 6.0, 12.0), sizes=(1.0,), noises=(0.003, 0.03))
    keep = np.flatnonzero(fit.fin & (fit.log_l > fit.log_l[fit.fin].max() - 120.0))
    x = fit.white(fit.theta[keep])
    z0, _ = base(x)
    print(f"spectra of the fit's network emulated to {base.err:.2f} sigma in all bins together, settings {base.set}")
    dens = np.zeros((12, fit.w.size))
    for m in range(12):
        use = [np.flatnonzero((j["network"] == m) & g["ok"] & np.isfinite(g["ln_l"])) for j, g in got]
        xs = np.concatenate([fit.white(fit.theta[j["row"][h]]) for (j, _), h in zip(got, use, strict=True)])
        zs = np.concatenate([g["mu"][h] / fit.sigma for (_, g), h in zip(got, use, strict=True)])
        ls = np.concatenate([g["ln_l"][h] for (_, g), h in zip(got, use, strict=True)])
        b, _ = base(xs)
        change = Regression(xs, zs - b)
        top = ls > ls.max() - 8
        miss = (fit.log_like(change.loo + b) - ls)[top]
        dz, var = change(x)
        ll = np.minimum(fit.log_like(z0 + dz) - 0.5 * var, fit.log_l[fit.fin].max() + 3.0)  # better than that: an extrapolation
        for beta in np.append(np.arange(1.0, 0.1, -0.05), 0.1):
            lp = fit.log_v[keep] + beta * ll + (1 - beta) * fit.log_l[keep]
            p = np.exp(lp - lp.max())
            p /= p.sum()
            if 1 / (p**2).sum() >= MIN_POINTS:
                break
        shift = p @ fit.ratio["S/C"][keep] - fit.w @ fit.ratio["S/C"]
        print(
            f"  network {m:2d}: emulated S/C shift {shift:+.3f}, beta {beta:.2f}, points {1 / (p**2).sum():.0f}; a draw left out is predicted to "
            f"{change.err:.2f} sigma {change.set}, ln L of the best draws to {np.sqrt(np.mean(miss**2)):.2f}",
            flush=True,
        )
        dens[m, keep] = (1 - FLOOR) * p
        dens[m] += FLOOR * fit.w
    return dens


def report(fit, case, est, n_picked):
    s0 = fit.w @ fit.ratio["S/C"]
    print(f"{case}: log10 S/C of the fit {s0:+.3f} +- {np.sqrt(fit.w @ (fit.ratio['S/C'] - s0) ** 2):.3f}")
    s, e = est["S/C"], est["S/C err"]
    for m in range(12):
        print(
            f"  network {m:2d}: S/C shift {s[m]:+.3f} +- {e[m]:.3f}, effective draws {est['ess'][m]:5.1f} of {n_picked[m]}, "
            f"best ln L {est['best'][m]:.1f}, ln evidence {est['ln_z'][m]:+.1f}"
        )
    ok = (est["ess"] >= SETTLED_DRAWS) & (e <= SETTLED_ERROR)
    less = np.sqrt(max((s**2 - e**2).mean(), 0.0))
    print(f"  mean {s.mean():+.3f}, rms {np.sqrt((s**2).mean()):.3f}, less sampling noise {less:.3f}; settled {ok.sum()} of 12", flush=True)
    return ok


def main():
    case, out, rnd, n = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    fit, nets = Fit(case), np.load(NETWORKS)
    ln_f = np.array([nets["ln_f"][np.flatnonzero(nets["kind"][:, 1] == m)[0]] for m in range(12)])
    rng = np.random.default_rng(200 + rnd)
    share, dens, got = np.full(12, 1 / 12), np.tile(fit.w, (12, 1)), rounds(out, rnd)
    if rnd:
        res = solved(got)
        ok = report(fit, case, estimate(fit, res), [len(r[0]) for r in res])
        share = np.where(ok, 0.25, 1.0)  # a settled network still gets some draws
        share /= share.sum()
        dens = propose(fit, case, got)
        dens /= dens.sum(1, keepdims=True)
    saved = np.load(ROWS / f"rows/{case}_f32.npz")
    chem = slice(0, fit.names.index("Tint") + 1)  # the parameters the chemistry depends on

    def nearest(row, th0):
        return ((fit.white(fit.theta[row])[:, None, chem] - fit.white(th0)[None, :, chem]) ** 2).sum(2).argmin(1)

    new = {k: [] for k in ("network", "row", "times", "theta", "theta0", "y0", "ln_f")}

    def add(m, row, times, th0, y0, f):
        near = nearest(row, th0)
        k = len(row)
        for name, v in zip(new, ([m] * k, row, times, fit.theta[row], th0[near], y0[near].astype(float), [f] * k), strict=True):
            new[name] += list(v)

    for m in range(12):
        row, times = np.unique(rng.choice(fit.w.size, round(n * share[m]), p=dens[m]), return_counts=True)
        th0, y0 = saved["theta"], saved["Y"]
        if rnd:  # start from the columns already solved under this network
            use = [np.flatnonzero((j["network"] == m) & g["ok"]) for j, g in got]
            th0 = np.concatenate([fit.theta[j["row"][h]] for (j, _), h in zip(got, use, strict=True)])
            y0 = np.concatenate([g["y"][h] for (_, g), h in zip(got, use, strict=True)])
        add(m, row, times, th0, y0, ln_f[m])
    if rnd == 0:
        add(-1, rng.choice(fit.w.size, N_CHECK, replace=False, p=fit.w), [1] * N_CHECK, saved["theta"], saved["Y"], np.zeros(ln_f.shape[1]))
    else:  # a check: draws of round 0 solved again from other columns
        for m in range(12):
            j, g = got[0]
            h = np.flatnonzero((j["network"] == m) & g["ok"])
            h = h[np.argsort(-g["ln_l"][h])][:2]
            use = np.setdiff1d(np.flatnonzero((j["network"] == m) & g["ok"]), h)
            if rnd == 1:
                add(100 + m, j["row"][h], [1] * h.size, fit.theta[j["row"][use]], g["y"][use], ln_f[m])
    np.savez(out / f"jobs_{rnd}.npz", density=dens, **{k: np.array(v) for k, v in new.items()})
    print(f"round {rnd}: {len(new['row'])} solves")


if __name__ == "__main__":
    main()
