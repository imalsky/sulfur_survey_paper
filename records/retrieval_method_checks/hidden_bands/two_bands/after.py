"""Everything that only needs the emulator of the last round.  python after.py CLOUD {data,gases,fakes} [N]   (workspace python)

data: the score with published spectra, with a detector left out and with the survey's MIRI errors.  gases: the score of each other gas (with it minus
without it, CS2 free in both).  fakes: N spectra without CS2, drawn from the no-CS2 posterior of the real data plus noise, and N with it, scored alike.
"""

import json
import sys
import time

import emulate as E
import jax
import jax.numpy as jnp
import numpy as np

CLOUD, WHAT = sys.argv[1], sys.argv[2]
N = int(sys.argv[3]) if len(sys.argv) > 3 else 0
F = lambda v: jnp.asarray(v, jnp.float32)
PREDICT = E.train(*E.load(E.LAST + 1))
OFFSETS = E.PRIOR_COV - E.S["cov"]
PARTS = {"A": ("MIRI",), "B": ("F444W", "NRS2")}


def whitening(cov, k):
    """Whitening matrix of the bins k, zero for the rest, and its constant: so that every case has one shape."""
    w = np.zeros((k.size, k.size))
    c = np.linalg.cholesky((cov + OFFSETS)[np.ix_(k, k)])
    w[np.ix_(k, k)] = np.linalg.inv(c)
    return F(w), -np.log(np.diag(c)).sum() - 0.5 * k.sum() * np.log(2 * np.pi)


@jax.jit
def run(y, w, w_more, off, key):
    """Posterior of the kept bins, and ln of the mean likelihood ratio of (kept + hidden) over kept, for each hidden set."""

    def depth(u):
        x = E.parameters(u, True)
        return PREDICT(jnp.where(off, -30.0, x))

    like = lambda u: -0.5 * ((w @ (y - depth(u))) ** 2).sum()
    u, ll, z, done, n, _ = E.smc(like, len(E.NAMES), key)
    r = y - jax.lax.map(depth, u, batch_size=1024)
    more = -0.5 * ((r @ w_more.transpose(0, 2, 1)) ** 2).sum(-1) - ll
    return (
        jax.nn.logsumexp(more, axis=1) - jnp.log(E.PARTICLES),
        z,
        done,
        jnp.quantile(E.LO + (E.HI - E.LO) * u, F([0.16, 0.5, 0.84]), axis=0),
    )


def predictive(y, cov, name, off, seed=0):
    """Ln predictive density of the hidden bins, all and by detector, and the CS2 amount."""
    h = E.hidden(name)
    k = np.logical_not(h)
    w, c = whitening(cov, k)
    more = [whitening(cov, k | (h & np.isin(E.GROUP, g))) for g in (PARTS[name], *[(q,) for q in PARTS[name]])]
    off = np.isin(E.NAMES, off)
    lp, z, done, q = run(F(y), w, jnp.stack([m[0] for m in more]), jnp.asarray(off), jax.random.key(seed))
    if not bool(done):
        raise RuntimeError(f"hide {name}: the sampler did not reach full power")
    return np.asarray(lp, float) + [m[1] - c for m in more], np.asarray(q)[:, E.CS2].round(2).tolist()


def score(y, cov, name, gas=("CS2",), others=(), seed=0):
    a, amount = predictive(y, cov, name, others, seed)
    b, _ = predictive(y, cov, name, (*gas, *others), seed)
    return (a - b).round(2).tolist(), amount


def write(row):
    with (E.HERE / f"after_{CLOUD}_{WHAT}.jsonl").open("a") as f:
        f.write(json.dumps(row) + "\n")
    print(row, flush=True)


y, cov = E.S["y"], E.S["cov"]
t = time.time()
if WHAT == "data":
    write({"data": "ours", **{h: score(y, cov, h) for h in "AB"}, "again": {h: score(y, cov, h, seed=1) for h in "AB"}})
    s = np.load(E.HERE / "swaps.npz")
    for name in [k for k in s.files if not k.endswith(" cov")]:
        write({"data": json.loads(name), **{h: score(s[name], s[name + " cov"], h) for h in "AB"}})
elif WHAT == "gases":
    for gas in [g for g in E.GASES if g != "CS2"]:
        write(
            {
                "gas": gas,
                **{h: score(y, cov, h, (gas,))[0] for h in "AB"},
                "no CS2": {h: score(y, cov, h, (gas,), ("CS2",))[0] for h in "AB"},
            }
        )
elif WHAT == "fakes":
    f, meta = np.load(E.HERE / f"spectra_{CLOUD}_{E.LAST}.npz"), np.load(E.HERE / f"points_{CLOUD}_{E.LAST}.npz")
    rng = np.random.default_rng(3 if N == 100 else 1000 + N)
    root = np.linalg.cholesky(cov)
    for truth in (False,) if "only" in sys.argv else (False, True):
        c = E.CASES.index(("none", truth))
        mine = np.flatnonzero((meta["case"] == c) & np.isfinite(f["d"]).all(1))
        lw = E.ln_p(f["d"][mine], np.ones(y.size, bool)) - E.ln_p(meta["emulated"][mine], np.ones(y.size, bool))
        pick = rng.choice(mine, N, p=np.exp(lw - np.logaddexp.reduce(lw)))
        for n, i in enumerate(pick):  # true spectra, not emulated ones
            fake = f["d"][i] + root @ rng.normal(size=y.size)
            write(
                {
                    "cs2_in": truth,
                    "n": n,
                    "amount_in": round(float(f["x"][i][E.CS2]), 2),
                    **{h: score(fake, cov, h) for h in "AB"},
                }
            )
print(f"AFTER DONE {CLOUD} {WHAT} {(time.time() - t) / 60:.1f} min", flush=True)
