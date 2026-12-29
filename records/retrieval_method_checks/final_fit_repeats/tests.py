"""Tests first made on earlier fits, repeated on the final ones from their saved spectra or posterior. CPU.

    python <this file> OUT_DIR [TEST ...]    from the vulcan-retrieval root; TEST: check early jump noise offset mass spots
                                             (default all)
Row weights are exp(ln L changed - ln L of the fit), after one common move of ln R0 (shift_fits.py). Shifts are weighted
means after minus before, in dex, with bootstrap errors; `sd` is the fit's own posterior width.
"""
import sys
from pathlib import Path

import h5py
import jax
import jax.numpy as jnp
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp

CHECKS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CHECKS / "ld_grid_shift/scripts"))
from shift_fits import PLANET, SURVEY, pareto_k, radius_slopes  # noqa: E402

from retrieval_framework import stellar  # noqa: E402
from retrieval_framework.nautilus_report import config_from_json, weights  # noqa: E402
from retrieval_framework.nuisance import make_nuisance_marginal  # noqa: E402

PAPER = CHECKS.parents[1]
DRAWS = PAPER / "scratch/ld_shift/gpu"
sys.path.insert(0, str(CHECKS / "reweighting/scripts"))
import spots as S  # noqa: E402

LN10 = np.log(10)
SHARES = (1.0, 0.5, 0.25, 0.125)
EDGES_UM, JUMP_PRIOR = (2.893, 3.391), 150e-6
OLD_JUMPS = {"gj3470b": ((32, -23), (32, 0)), "hd189733b": ((-25, 1), (34, 0), (17, 0)), "wasp80b": ((72, -21), (67, 0), (34, 0))}
LAW = 0.012  # ramp_halves_and_flux.log: fraction of the depth per 1e5 electrons a column and integration
OUT = Path(sys.argv[1])
table = []


def ratios(theta, names):
    """log10 of S/C, S/O, C/O and O/H, in solar units."""
    z, c, s = (theta[:, names.index(k)] / LN10 for k in ("lnZ", "c_o", "s_o"))
    return np.c_[s - c, s, c, z + 1]


def median(x, w):
    i = np.argsort(x)
    c = np.cumsum(w[i]) - w[i] / 2
    return np.interp(0.5, c / w.sum(), x[i])


class Fit:
    """One final fit: its picked rows, their spectra and its likelihood."""

    def __init__(self, case):
        folder = SURVEY / f"{case}_all_nautilus"
        self.case, self.cfg = case, config_from_json(folder / "config.json")
        self.obs, self.post = dict(np.load(folder / "observations.npz")), np.load(folder / "nautilus_posterior.npz")
        rows, z = dict(np.load(DRAWS / case / "rows.npz")), dict(np.load(DRAWS / case / "mu.npz"))
        self.names, self.theta, self.mu = [str(k) for k in rows["names"]], rows["theta"], z["mu"]
        self.group, self.good = self.obs["group"].astype(str), np.isfinite(z["mu"]).all(1)
        self.slope, _ = radius_slopes(rows, z)
        self.x = ratios(self.theta, self.names)
        w = weights(self.post["log_w"])
        self.full, self.full_w = ratios(self.post["theta"], [str(k) for k in self.post["param_names"]]), w
        self.sd = np.sqrt(w @ (self.full - w @ self.full) ** 2)
        self.w0 = np.where(self.good, rows["iw"], 0.0)
        self.w0 /= self.w0.sum()
        i = self.names.index("lnR0")
        self.radius, self.lo, self.hi = self.theta[:, i], self.post["prior_lo"][i], self.post["prior_hi"][i]
        self.old = self.log_l()(0.0)
        self.miss = np.abs(self.old - rows["log_l"])[self.good]

    def log_l(self, depth=None, eps=1.0, sigma=None, correlation=0, group=None):
        """ln L of every row as a function of the common move of ln R0, with parts of the data or model changed."""
        group = self.group if group is None else group
        order = [self.cfg.offset_reference] + [g for g in dict.fromkeys(group) if g != self.cfg.offset_reference]
        corr = self.obs["correlation"] if isinstance(correlation, int) else correlation
        marginal = make_nuisance_marginal(self.cfg, order, group, corr)
        sig = jnp.asarray(self.obs["sigma"] if sigma is None else sigma)
        data = jnp.asarray(self.obs["depth"] if depth is None else depth)
        run = jax.jit(jax.vmap(lambda m: marginal.log_marginal(marginal.stats(m, data, sig), sig)))
        return lambda move: np.asarray(run(jnp.asarray((self.mu + move * self.slope) * eps)))

    def weigh(self, log_l):
        """Best common move, and each row's ln of its new weight before normalising."""

        def raw(move):
            inside = self.good & (self.radius + move >= self.lo) & (self.radius + move <= self.hi)
            return np.where(inside, log_l(move) - self.old, -np.inf)

        def spread(move):
            v = np.log(self.w0 + 1e-300) + raw(move)
            return logsumexp(2 * v) - 2 * logsumexp(v)

        grid = np.linspace(-0.02, 0.02, 41)
        near = grid[np.argmin([spread(g) for g in grid])]
        best = minimize_scalar(spread, bounds=(near - 1e-3, near + 1e-3), method="bounded", options={"xatol": 1e-6}).x
        return raw(min((best, 0.0), key=spread))

    def record(self, test, choice, share, d):
        """Shift of the ratios with the rows' ln weight changes d; append to the table and print."""
        v = self.w0 * np.exp(d - d.max())
        v /= v.sum()
        shift = v @ self.x - self.w0 @ self.x
        j = np.random.default_rng(0).integers(0, len(v), (300, len(v)))
        boot = [(v[i] @ self.x[i]) / v[i].sum() - (self.w0[i] @ self.x[i]) / self.w0[i].sum() for i in j]
        n0, n, k = 1 / (self.w0 @ self.w0), 1 / (v @ v), pareto_k(np.exp(d[self.good] - d.max()))
        ok = n >= max(500, 0.2 * n0) and k <= 0.7
        row = {"test": test, "case": self.case, "choice": choice, "share": share, "n_eff": n, "n_before": n0, "k": k, "pass": ok}
        for q, a, e, s in zip(("SC", "SO", "CO", "OH"), shift, np.std(boot, 0), self.sd, strict=True):
            row |= {q: a, f"{q}_err": e, f"{q}_sd": a / s}
        row["ln_z"] = logsumexp(np.log(self.w0 + 1e-300) + d)
        table.append(row)
        text = ", ".join(f"{q} {row[q]:+.3f}+-{row[q + '_err']:.3f} ({row[q + '_sd']:+.2f})" for q in ("SC", "SO", "CO", "OH"))
        print(f"{test:6s} {self.case:10s} {choice:22s} x{share:5.3f} n {n:5.0f}/{n0:.0f} k {k:+.2f} {'ok  ' if ok else 'FAIL'} {text} lnZ {row['ln_z']:+.2f}", flush=True)
        return v, ok


fits = {}


def fit(case):
    if case not in fits:
        fits[case] = Fit(case)
    return fits[case]


def shares(f, test, choice, make):
    """Record a change in full and, until one passes, in part. make(share) gives the ln L function."""
    for share in SHARES:
        if f.record(test, choice, share, f.weigh(make(share)))[1]:
            break


def check():
    for case in PLANET:
        f = fit(case)
        picked = [median(x[f.good], f.w0[f.good]) for x in f.x.T]
        full = [median(x, f.full_w) for x in f.full.T]
        off = (np.array(picked) - full) / f.sd
        fine = np.quantile(f.miss, 0.99) <= 0.02 and np.abs(off).max() <= 0.1
        print(f"check {case:10s} {f.good.sum()} rows, {1 / (f.w0 @ f.w0):.0f} effective; ln L 99 % within {np.quantile(f.miss, 0.99):.1e}, largest {f.miss.max():.1e}; "
              f"medians S/C {10 ** full[0]:.2f} S/O {10 ** full[1]:.2f} C/O {0.549 * 10 ** full[2]:.3f} O/H {10 ** full[3]:.1f}; picked - full {off.round(3)} sd; S/C sd {f.sd[0]:.2f}: {'ok' if fine else 'FAIL'}", flush=True)


def early():
    for case, visit in (("hatp1b", "HAT-P-1b"), ("wasp39b", "WASP-39b"), ("hatp26b", "HAT-P-26b"), ("hatp30b", "HAT-P-30b"), ("ngts2b", "NGTS-2b"),
                        ("toi1130b", "TOI-1130b"), ("wasp15b", "WASP-15b"), ("wasp96b", "WASP-96b")):
        f = fit(case)
        use, o = f.group == "NRS1", f.obs
        files = sorted((PAPER / "data/inhouse_reductions" / visit / "nrs1").glob("Stage3/*/*/S3_*_SpecData.h5"))
        with h5py.File(files[-1]) as h:  # the newest run: file names hold its date
            wave, column = h["wave_1d"][:], np.nanmedian(h["optspec"][:], axis=0) / 1e5
        flux = np.array([np.nanmedian(column[(wave >= a) & (wave < b)]) for a, b in zip(o["wl_lo"][use], o["wl_hi"][use], strict=True)])
        change = LAW * flux * o["depth"][use]
        change -= np.average(change, weights=o["sigma"][use] ** -2)
        print(f"early {case}: flux {flux.min():.2f}-{flux.max():.2f}, change {1e6 * change.min():+.0f} to {1e6 * change.max():+.0f} ppm, rms {1e6 * change.std():.0f}, median error {1e6 * np.median(o['sigma'][use]):.0f}")

        def make(share, use=use, change=change, f=f):
            d = f.obs["depth"].copy()
            d[use] += share * change
            return f.log_l(depth=d)

        shares(f, "early", "line, full (K=1)", make)
        for part in (-0.5, 0.25, 0.5, 0.75) if case in ("hatp1b", "wasp39b") else (0.5,):
            f.record("early", f"K={part}", part, f.weigh(make(part)))


def jump():
    for case, old in OLD_JUMPS.items():
        f = fit(case)
        o, use = f.obs, f.group == "F322W2"
        step = [use * np.clip((o["wl_hi"] - e) / (o["wl_hi"] - o["wl_lo"]), 0, 1) for e in EDGES_UM]
        cov = o["correlation"] * np.outer(o["sigma"], o["sigma"]) + JUMP_PRIOR**2 * sum(np.outer(s, s) for s in step)
        sig = np.sqrt(np.diag(cov))
        v, _ = f.record("jump", "free jumps", 1.0, f.weigh(f.log_l(sigma=sig, correlation=cov / np.outer(sig, sig))))
        G, inv = np.array(step)[:, use], np.linalg.inv(cov[np.ix_(use, use)])
        # each row's jumps at its own radius; the common move is within the free jumps' errors
        miss = (o["depth"] - f.mu)[:, use]
        t = f.slope[:, use]
        x = ((miss @ inv) * t).sum(1) / ((t @ inv) * t).sum(1)
        each = JUMP_PRIOR**2 * (miss - x[:, None] * t) @ inv @ G.T
        var = JUMP_PRIOR**2 * np.eye(2) - JUMP_PRIOR**4 * G @ inv @ G.T
        q = f.good
        m = v[q] @ each[q]
        e = np.sqrt(np.diag(var) + v[q] @ (each[q] - m) ** 2)
        print(f"jump {case}: free jumps {1e6 * m[0]:+.0f} +- {1e6 * e[0]:.0f} and {1e6 * m[1]:+.0f} +- {1e6 * e[1]:.0f} ppm")
        for a, b in (tuple(1e6 * m), *old):
            shares(f, "jump", f"out {a:+.0f},{b:+.0f} ppm", lambda s, a=a, b=b, f=f, step=step: f.log_l(depth=f.obs["depth"] - 1e-6 * s * (a * step[0] + b * step[1])))


def noise():
    for case in PLANET:
        f = fit(case)
        r = f.obs["correlation"]

        def make(share, r=r, f=f):
            return f.log_l(correlation=(1 - share) * r + share * np.eye(len(r)))

        shares(f, "noise", "independent errors", make)


def offset():
    f = fit("hd209458b")
    g = np.where(f.group == "MIRI", f.cfg.offset_reference, f.group)
    d = f.weigh(f.log_l(group=g))
    v, _ = f.record("offset", "MIRI offset at 0", 1.0, d)
    for name in f.names[10:]:
        x = f.theta[:, f.names.index(name)]
        text = []
        for w in (f.w0, v):
            i = np.argsort(x)
            c = np.cumsum(w[i])
            text.append("{:.2f} [{:.2f}, {:.2f}]".format(*np.interp((0.5, 0.16, 0.84), c, x[i])))
        print(f"offset hd209458b {name}: {text[0]} -> {text[1]}")


def mass():
    for case in PLANET:
        f = fit(case)
        s = f.cfg.prior_lnM_sigma
        m, w = f.post["theta"][:, [str(k) for k in f.post["param_names"]].index("lnM")], f.full_w
        v = w * np.exp(-0.5 * (m / (0.1 * s)) ** 2 + 0.5 * (m / s) ** 2)
        v /= v.sum()
        a = v @ f.full - w @ f.full
        n, n0 = 1 / (v @ v), 1 / (w @ w)
        k = pareto_k((v / np.maximum(w, 1e-300))[w > 0])
        table.append({"test": "mass", "case": case, "choice": "mass held", "share": 1.0, "n_eff": n, "n_before": n0, "k": k, "pass": n >= 500}
                     | {q: x for q, x in zip(("SC", "SO", "CO", "OH"), a, strict=True)} | {f"{q}_sd": x for q, x in zip(("SC", "SO", "CO", "OH"), a / f.sd, strict=True)})
        print(f"mass   {case:10s} prior {s:.3f}, posterior {w @ m:+.3f}; n {n:.0f}/{n0:.0f} k {k:+.2f} " + ", ".join(f"{q} {x:+.3f} ({x / t:+.2f})" for q, x, t in zip(("SC", "SO", "CO", "OH"), a, f.sd, strict=True)), flush=True)


def factor(log_s, teff, grid_t, cover, t_het, faculae=0.0):
    """Stellar factor of each bin (Rackham et al. 2018) for a cover at t_het and one of faculae 100 K hotter than the star."""
    at = lambda t: np.array([np.interp(t, grid_t, c) for c in log_s.T])  # noqa: E731
    return 1 / (1 - cover * (1 - np.exp(at(t_het) - at(teff))) - faculae * (1 - np.exp(at(teff + 100.0) - at(teff))))


def spots():
    grid = stellar.load_grid(stellar.grid_path())
    for case in ("gj3470b", "hatp26b", "toi1130b", "wasp166b"):
        f = fit(case)
        o, g = f.obs, f.group
        teff, logg, sptype = S.HOSTS[case]
        star, t_spot = (S.bin_log_s(grid, o, logg), teff, grid.teff_k), 0.418 * teff + 1620.0
        mean, up, fs, fs_up, ff, ff_up = (0.01 * v for v in S.COVER[sptype])
        cases = {"typical": factor(*star, mean, t_spot), "typical +1 sigma": factor(*star, up, t_spot),
                 "spots+faculae": factor(*star, fs, t_spot, ff), "spots+faculae +1 sigma": factor(*star, fs_up, t_spot, ff_up)}
        visit = np.array([S.VISITS.get(k, k) for k in g])
        visits = list(dict.fromkeys(visit))
        cover = abs(np.random.default_rng(12).normal(size=(40, len(visits)))) * up
        snr = (o["depth"] / o["sigma"]) ** 2
        grey = lambda e: e / (e @ snr / snr.sum())  # noqa: E731
        for name, eps in cases.items():
            e = grey(eps)
            print(f"spots {case} {name}: factor without its grey part {e.min():.4f}-{e.max():.4f}, up to {1e6 * np.abs((e - 1) * o['depth']).max():.0f} ppm")
            shares(f, "spots", name, lambda s, e=e, f=f: f.log_l(eps=1 + s * (e - 1)))
        each = [f.weigh(f.log_l(eps=grey(factor(*star, np.array([c[visits.index(v)] for v in visit]), t_spot)))) for c in cover]
        f.record("spots", "40 covers averaged", 1.0, logsumexp(each, axis=0) - np.log(40))


OUT.mkdir(parents=True, exist_ok=True)
for name in sys.argv[2:] or ("check", "early", "jump", "noise", "offset", "mass", "spots"):
    globals()[name]()
    if table:
        pd.DataFrame(table).round(5).to_csv(OUT / f"shifts_{name}.csv", index=False)
        table.clear()
