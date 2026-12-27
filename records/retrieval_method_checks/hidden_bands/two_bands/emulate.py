"""Sampled version of hide.py: an emulator of the model, corrected with the model itself.  (workspace python)

    python emulate.py CLOUD ROUND     reads setup_CLOUD.npz and spectra_CLOUD_0..ROUND-1.npz, writes points_CLOUD_ROUND.npy
    python emulate.py CLOUD score     reads the spectra of the last round, writes score_CLOUD.json

Round 0 is a wide box. Later rounds train the emulator on all spectra so far, sample each case (hide A, hide B or nothing, with and without CS2)
by sequential Monte Carlo at a falling temperature, and ask for the true spectra there. In the last round (temperature 1) each sample is weighted with the
true likelihood over the emulated one, so the score does not rest on the emulator.
"""

import json
import os
import sys
import time
from pathlib import Path

os.environ["XLA_PYTHON_CLIENT_MEM_FRACTION"] = "0.05"  # 2.4 GB: the card is shared
import jax
import jax.numpy as jnp
import numpy as np
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
CLOUD, ROUND = sys.argv[1], sys.argv[2]
S = dict(np.load(HERE / f"setup_{CLOUD}.npz"))
NAMES = [str(n) for n in S["names"]]
GROUP = S["group"].astype(str)
TEMPERATURE = {1: 40.0, 2: 10.0, 3: 3.0, 4: 1.0, 5: 1.0}
LAST = 5
N_BOX, N_ROUND, N_LAST = 1600, 1500, 3000  # spectra in round 0, in each later round, and in the last
OFFSET_SD, SLOPE_SD = 1e-3, 1e-3  # depth, and depth per um: far wider than the data allow, the same in both fits
GASES = ("CS2", "log_so2", "H2O", "CO", "CO2", "CH4", "NH3", "HCN", "H2S")
FLOOR = 1e-9  # a gas below this leaves no mark
HIDE = {"A": (("MIRI",), 6.25, 7.0), "B": (("F444W", "NRS2", "G395M"), 4.47, 4.86), "none": ((), 0, 0)}
CASES = [(h, c) for h in HIDE for c in (True, False)]
NET = (256, 256, 256)
N_NETS, STEPS, BATCH = 4, 20000, 512
PARTICLES, MOVES, ESS_KEEP = 8192, 60, 0.7
SPREAD = 5e-4  # depth: spectra this far from the data count half in the training

rng = np.random.default_rng(7)
PRIOR_COV = (
    S["cov"] + S["nuisance"] @ np.diag([OFFSET_SD**2] * (S["nuisance"].shape[1] - 1) + [SLOPE_SD**2]) @ S["nuisance"].T
)
SIGMA = np.sqrt(np.diag(S["cov"]))


def hidden(name):
    det, lo, hi = HIDE[name]
    return np.isin(GROUP, det) & (S["wl_lo"] >= lo) & (S["wl_hi"] <= hi)


def gaussian(k):
    """Whitening matrix and constant of the bins k, offsets integrated."""
    c = np.linalg.cholesky(PRIOR_COV[np.ix_(k, k)])
    return np.linalg.inv(c), -np.log(np.diag(c)).sum() - 0.5 * k.sum() * np.log(2 * np.pi)


def ln_p(d, k):
    w, const = gaussian(k)
    r = (S["y"][k] - d[:, k]) @ w.T
    return const - 0.5 * (r**2).sum(1)


def features(x):
    x = np.array(x, float)
    for g in GASES:
        i = NAMES.index(g)
        x[:, i] = np.log10(10 ** x[:, i] + FLOOR)
    return x


def base(x):
    return S["level"] * np.exp(2 * x[:, NAMES.index("ln_r")])[:, None]


def load(last):
    f = [np.load(HERE / f"spectra_{CLOUD}_{r}.npz") for r in range(last)]
    x, d = np.concatenate([q["x"] for q in f]), np.concatenate([q["d"] for q in f])
    ok = np.isfinite(d).all(1)
    return x[ok], d[ok]


def net(params, z):
    for w, b in params[:-1]:
        z = jax.nn.gelu(z @ w + b)
    w, b = params[-1]
    return z @ w + b


def train(x, d):
    """Return an emulator of the depths, trained on (x, d), and each net's own answer."""
    f = features(x)
    m, s = f.mean(0), f.std(0) + 1e-9
    t = d / base(x) - 1
    tm, ts = t.mean(0), t.std()
    off = S["y"] - d
    off = off - off.mean(1, keepdims=True)
    weight = 1 / (1 + np.sqrt((off**2).mean(1)) / SPREAD)
    z, y = jnp.asarray((f - m) / s, jnp.float32), jnp.asarray((t - tm) / ts, jnp.float32)
    w = jnp.asarray((weight[:, None] * base(x) * ts / SIGMA), jnp.float32)
    sizes = (z.shape[1], *NET, y.shape[1])

    def init(key):
        keys = jax.random.split(key, len(sizes) - 1)
        return [(jax.random.normal(k, (a, b)) / jnp.sqrt(a), jnp.zeros(b)) for k, a, b in zip(keys, sizes, sizes[1:])]

    def loss(p, i):
        return jnp.mean((w[i] * (net(p, z[i]) - y[i])) ** 2)

    @jax.jit
    def fit(key):
        p = init(key)
        a = jax.tree.map(jnp.zeros_like, p)

        def step(state, n):
            p, a, b, key = state
            key, sub = jax.random.split(key)
            g = jax.grad(loss)(p, jax.random.randint(sub, (BATCH,), 0, len(z)))
            a = jax.tree.map(lambda u, v: 0.9 * u + 0.1 * v, a, g)
            b = jax.tree.map(lambda u, v: 0.999 * u + 0.001 * v * v, b, g)
            rate = 2e-3 * 0.5 * (1 + jnp.cos(jnp.pi * n / STEPS)) + 1e-6
            c1, c2 = 1 - 0.9 ** (n + 1.0), 1 - 0.999 ** (n + 1.0)
            p = jax.tree.map(lambda q, u, v: q - rate * (u / c1) / (jnp.sqrt(v / c2) + 1e-8), p, a, b)
            return (p, a, b, key), 0.0

        return jax.lax.scan(step, (p, a, a, key), jnp.arange(STEPS))[0][0]

    nets = jax.lax.map(fit, jax.random.split(jax.random.key(3), N_NETS))
    f0, f1, t0, t1 = [jnp.asarray(v, jnp.float32) for v in (m, s, tm + 1, ts)]

    def predict(x):
        """Depths of one parameter vector."""
        z = (jnp.where(IS_GAS, jnp.logaddexp(x * LN10, jnp.log(FLOOR)) / LN10, x) - f0) / f1
        return (
            (jax.vmap(lambda p: net(p, z))(nets).mean(0) * t1 + t0)
            * S["level"].astype(jnp.float32)
            * jnp.exp(2 * x[NAMES.index("ln_r")])
        )

    return predict


LN10 = float(np.log(10))
IS_GAS = np.isin(NAMES, GASES)
LO, HI = jnp.asarray(S["lo"], jnp.float32), jnp.asarray(S["hi"], jnp.float32)
MASS, CS2 = NAMES.index("mass"), NAMES.index("CS2")


def parameters(u, cs2):
    """Parameters of a point of the unit cube: uniform priors, and the measured mass."""
    x = LO + (HI - LO) * u
    x = x.at[MASS].set(
        1 + S["mass_sigma"].astype(jnp.float32) * jax.scipy.stats.norm.ppf(jnp.clip(u[MASS], 1e-6, 1 - 1e-6))
    )
    return jnp.where(cs2, x, x.at[CS2].set(-30.0))


def smc(ln_like, dims, key, temperature=1.0):
    """Sample prior x likelihood^(1/temperature) on the unit cube. Return the particles and ln Z.

    Each step raises the power until the weights keep an effective share of ESS_KEEP, resamples, and moves every particle MOVES times
    by differential evolution (ter Braak 2006).
    """
    like = jax.vmap(ln_like)
    k0, key = jax.random.split(key)
    u = jax.random.uniform(k0, (PARTICLES, dims))
    top = 1.0 / temperature

    def next_power(ll, b):
        def ess(c):
            w = jax.nn.softmax((c - b) * ll)
            return 1 / (w**2).sum() / PARTICLES

        def halve(_, lh):
            mid = 0.5 * (lh[0] + lh[1])
            good = ess(mid) > ESS_KEEP
            return jnp.where(good, mid, lh[0]), jnp.where(good, lh[1], mid)

        c = jax.lax.fori_loop(0, 30, halve, (b, top))[0]
        return jnp.where(ess(top) > ESS_KEEP, top, jnp.maximum(c, b + 1e-7))

    half = PARTICLES // 2

    def move(state, key):
        """Move each half with jumps between particles of the other, which stand still; a point outside the cube is refused."""
        u, ll, b = state
        taken = 0.0
        for mine in (0, 1):
            a, c, d, e, f, g = jax.random.split(jax.random.fold_in(key, mine), 6)
            other = u[(1 - mine) * half : (2 - mine) * half]
            here = slice(mine * half, (mine + 1) * half)
            i, j = jax.random.randint(a, (2, half), 0, half)
            jump = jnp.where(
                jax.random.uniform(c, (half, 1)) < 0.1,
                1.0,
                2.38 / jnp.sqrt(2 * dims) * jnp.exp(jax.random.normal(d, (half, 1)) - 0.7),
            )
            some = jax.random.uniform(f, (half, dims)) < jnp.where(jnp.arange(half)[:, None] % 2, 1.0, 0.3)
            v = u[here] + some * jump * (other[i] - other[j]) + 1e-5 * jax.random.normal(e, (half, dims))
            inside = ((v > 0) & (v < 1)).all(1)
            new = like(jnp.clip(v, 0, 1))
            yes = inside & (jnp.log(jax.random.uniform(g, (half,))) < b * (new - ll[here]))
            u = u.at[here].set(jnp.where(yes[:, None], v, u[here]))
            ll = ll.at[here].set(jnp.where(yes, new, ll[here]))
            taken += yes.mean() / 2
        return (u, ll, b), taken

    def step(s):
        u, ll, b, z, key, n, _ = s
        c = next_power(ll, b)
        lw = (c - b) * ll
        z = z + jax.nn.logsumexp(lw) - jnp.log(PARTICLES)
        key, k1, k2 = jax.random.split(key, 3)
        w = jnp.cumsum(jax.nn.softmax(lw))
        i = jnp.clip(
            jnp.searchsorted(w, (jnp.arange(PARTICLES) + jax.random.uniform(k1)) / PARTICLES), 0, PARTICLES - 1
        )
        (u, ll, _), yes = jax.lax.scan(move, (u[i], ll[i], c), jax.random.split(k2, MOVES))
        return u, ll, c, z, key, n + 1, yes[-1]

    start = (u, like(u), jnp.float32(0), jnp.float32(0), key, 0, jnp.float32(0))
    u, ll, b, z, _, n, yes = jax.lax.while_loop(lambda s: (s[2] < top) & (s[5] < 400), step, start)
    return u, ll, z, b == top, n, yes


def sample(predict, name, cs2, temperature, n):
    """Return n samples of the case's posterior at a temperature, their emulated depths, and its ln evidence."""
    k = np.logical_not(hidden(name))
    w, const = gaussian(k)
    w, y = jnp.asarray(w, jnp.float32), jnp.asarray(S["y"][k], jnp.float32)
    ln_like = lambda u: -0.5 * ((w @ (y - predict(parameters(u, cs2))[k])) ** 2).sum()
    runs = [
        jax.jit(lambda q: smc(ln_like, len(NAMES), q, temperature))(q) for q in jax.random.split(jax.random.key(11), 2)
    ]
    if not all(bool(r[3]) for r in runs):
        raise RuntimeError("the sampler did not reach full power in 400 steps")
    u = jnp.concatenate([r[0] for r in runs])[rng.choice(2 * PARTICLES, n, replace=False)]
    x = jax.vmap(lambda q: parameters(q, cs2))(u)
    z = [float(r[2]) + const / temperature for r in runs]
    print(f"  hide {name} {'with' if cs2 else 'without'} CS2, temperature {temperature:g}: ln Z {z[0]:.2f} {z[1]:.2f}, {int(runs[0][4])} steps, "
          f"moves taken {float(runs[0][5]):.2f}", flush=True)  # fmt: skip
    return np.asarray(x, float), np.asarray(jax.vmap(predict)(x), float), float(np.logaddexp(*z) - np.log(2))


def quantiles(v, w):
    o = np.argsort(v)
    return np.interp([0.16, 0.5, 0.84], np.cumsum(w[o]) / w.sum(), v[o]).round(3).tolist()


def score():
    """Weight the last round's samples with the true model and score the hidden bins."""
    f, meta = np.load(HERE / f"spectra_{CLOUD}_{LAST}.npz"), np.load(HERE / f"points_{CLOUD}_{LAST}.npz")
    out = {}
    for c, (name, cs2) in enumerate(CASES):
        mine = meta["case"] == c
        x, d = f["x"][mine], f["d"][mine]
        ok = np.isfinite(d).all(1)
        h = hidden(name)
        k = np.logical_not(h)
        lt = np.where(ok, ln_p(np.nan_to_num(d), k), -np.inf)
        lw = lt - ln_p(meta["emulated"][mine], k)
        w = np.exp(lw - lw.max())
        r = {"ess": round(float(w.sum() ** 2 / (w**2).sum())), "n": int(mine.sum()), "best_chi2_train": None,
             "ln_z": float(meta["ln_z"][c] + logsumexp(lw) - np.log(len(lw)))}  # fmt: skip
        r["parameters"] = {n: quantiles(x[:, i], w) for i, n in enumerate(NAMES)}
        for part in ("all", *(q for q in HIDE[name][0] if len(HIDE[name][0]) > 1 and (GROUP == q).any())):
            if name == "none":
                break
            hp = h if part == "all" else h & (GROUP == part)
            both = np.where(ok, ln_p(np.nan_to_num(d), k | hp) - ln_p(np.nan_to_num(d), k), -np.inf)
            r[f"ln_p_{part}"] = float(logsumexp(both + lw) - logsumexp(lw))
            g = np.exp(both - both.max()) * w / w.sum()
            r[f"error_{part}"] = float(np.sqrt(((g - g.sum() * w / w.sum()) ** 2).sum()) / g.sum())
        out[f"{name}{' CS2' if cs2 else ''}"] = r
    for name in HIDE:
        a, b = out[f"{name} CS2"], out[name]
        keys = [q for q in a if q.startswith("ln_p_")] if name != "none" else ["ln_z"]
        print(CLOUD, "hide", name, {q: round(a[q] - b[q], 2) for q in keys}, "errors", {q: [round(v[q], 2) for v in (a, b)] for q in a if q.startswith("error_")},
              "ess", a["ess"], b["ess"], "CS2", a["parameters"]["CS2"], "ln B of all other bins" if name != "none" else "ln B of all bins", round(a["ln_z"] - b["ln_z"], 2))  # fmt: skip
    (HERE / f"score_{CLOUD}.json").write_text(json.dumps(out, indent=1))


def main():
    if ROUND == "score":
        score()
        return
    r = int(ROUND)
    lo, hi = S["lo"].copy(), S["hi"].copy()
    if r == 0:
        half = {
            "ln_r": 0.06,
            "mass": 0.12,
            "log_cloud": 2.5,
            "t": 250.0,
            "log_so2": 2.5,
            "CO2": 2.0,
            "CH4": 2.5,
            "H2O": 1.8,
            "log_mie": 3.0,
        }
        for i, n in enumerate(NAMES):
            if n in half:
                lo[i], hi[i] = max(lo[i], S["start"][i] - half[n]), min(hi[i], S["start"][i] + half[n])
            elif n in GASES:
                lo[i], hi[i] = max(lo[i], -9.5), {"CO": -0.7, "H2S": -1.5}.get(n, -3.0)
        from scipy.stats import qmc

        np.save(HERE / f"points_{CLOUD}_0.npy", lo + (hi - lo) * qmc.Sobol(len(NAMES), seed=5).random(N_BOX))
        return
    t0 = time.time()
    x, d = load(r)
    new = len(np.load(HERE / f"spectra_{CLOUD}_{r - 1}.npz")["x"])
    predict = train(x, d)
    if (
        r > 1
    ):  # how far the previous emulator would be off on spectra it has not seen: hold the last fifth of the last round out
        cut = len(x) - new // 5
        held = train(x[:cut], d[:cut])
        e = (np.asarray(jax.vmap(held)(jnp.asarray(x[cut:], jnp.float32))) - d[cut:]) / SIGMA
        print(f"round {r}: {len(x)} spectra; unseen ones: rms {np.sqrt((e**2).mean()):.3f} sigma, worst bin {np.sqrt((e**2).mean(0)).max():.3f}, "
              f"99 % of |e| below {np.percentile(abs(e), 99):.2f}", flush=True)  # fmt: skip
    n = (N_LAST if r == LAST else N_ROUND) // (4 if r == LAST else len(CASES))
    xs, ds, case, zs = [], [], [], []
    for c, (name, cs2) in enumerate(CASES):
        m = n if r < LAST or name != "none" else n // 2
        q, e, z = sample(predict, name, cs2, TEMPERATURE[r], m)
        xs.append(q), ds.append(e), case.append(np.full(m, c)), zs.append(z)
    print(f"  {(time.time() - t0) / 60:.1f} min", flush=True)
    np.save(HERE / f"points_{CLOUD}_{r}.npy", np.concatenate(xs))
    np.savez(HERE / f"points_{CLOUD}_{r}.npz", case=np.concatenate(case), ln_z=zs, emulated=np.concatenate(ds))


if __name__ == "__main__":
    main()
