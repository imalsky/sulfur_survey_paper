"""The 6.6 um test on the published MIRI spectra's own finer bins.  python fine_score.py mie x   (after fine.py)

Near-infrared bins, errors and offsets as before; MIRI from one published spectrum at a time, 5 to 10 um. Hidden: the bins inside 6.3-6.95 um. Scores
for all hidden bins, for each one left out of the score, and with the published errors 1.4 times larger (our own errors for this visit are).
"""

import json

import emulate as E
import jax
import jax.numpy as jnp
import numpy as np

f = np.load(E.HERE / "fine_mie.npz")
import sys
from pathlib import Path

RAW = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/WASP-107b")


def table(t):
    lines = (RAW / f"WASP_107_b_3.12045_{t}.tbl").read_text().splitlines()
    head = next(x for x in lines if x.startswith("|"))
    e = [i for i, c in enumerate(head) if c == "|"]
    n = [x.strip() for x in head.strip("|").split("|")]
    rows = [[x[a:b].strip() for a, b in zip(e, e[1:])] for x in lines if x and x[0] not in "|\\"]
    v = np.array(
        [[float(r[n.index(q)] or "nan") for q in ("CENTRALWAVELNG", "PL_TRANDEP", "PL_TRANDEPERR1")] for r in rows]
    )
    v = v[(v[:, 0] > 5) & (v[:, 0] < 10)]
    return v[np.argsort(v[:, 0])] * [1, 0.01, 0.01]


group = f["group"].astype(str)
near = E.GROUP != "MIRI"
n_near = int(near.sum())
F = lambda v: jnp.asarray(v, jnp.float32)
ok = np.isfinite(f["d"]).all(1)
out = {}
for grid, sets in (("5453_1", ["5453_1"]), ("5285_1", ["5285_1", "5285_2", "5285_3"])):
    use = np.r_[np.arange(n_near), np.flatnonzero(group == grid)]
    t0 = table(sets[0])
    E.S["y"] = np.r_[E.S["y"][:0], np.load(E.HERE / "setup_mie.npz")["y"][near], t0[:, 1]]
    E.SIGMA = np.r_[np.sqrt(np.diag(np.load(E.HERE / "setup_mie.npz")["cov"]))[near], t0[:, 2]]
    x, d = f["x"][ok], f["d"][ok][:, use]
    order = np.random.default_rng(0).permutation(len(x))
    held = E.train(x[order[500:]], d[order[500:]])
    e = (np.asarray(jax.vmap(held)(F(x[order[:500]]))) - d[order[:500]]) / E.SIGMA
    print(
        grid,
        "emulator on 500 unseen spectra: rms",
        round(float(np.sqrt((e**2).mean())), 3),
        "sigma, worst bin",
        round(float(np.sqrt((e**2).mean(0)).max()), 3),
        flush=True,
    )
    predict = E.train(x, d)
    wl = np.r_[np.zeros(n_near), t0[:, 0]]
    h = (f["wl_lo"][use] > 6.27) & (f["wl_hi"][use] < 6.98) & (wl > 0)
    k = np.logical_not(h)
    nui = np.load(E.HERE / "setup_mie.npz")["nuisance"][near]
    N = np.zeros((use.size, nui.shape[1] + 1))
    N[:n_near, : nui.shape[1]] = nui
    N[n_near:, -1] = 1
    slope = np.abs(N).max(0)
    sd = np.where((np.abs(N) != 0).sum(0) > 0, E.OFFSET_SD, 0)

    def white(cov, q):
        w = np.zeros(cov.shape)
        c = np.linalg.cholesky((cov + N @ np.diag(sd**2) @ N.T)[np.ix_(q, q)])
        w[np.ix_(q, q)] = np.linalg.inv(c)
        return F(w), -np.log(np.diag(c)).sum() - 0.5 * q.sum() * np.log(2 * np.pi)

    @jax.jit
    def run(y, w, more, cs2, key):
        depth = lambda u: predict(E.parameters(u, cs2))
        like = lambda u: -0.5 * ((w @ (y - depth(u))) ** 2).sum()
        u, ll, z, done, *_ = E.smc(like, len(E.NAMES), key)
        r = y - jax.lax.map(depth, u, batch_size=1024)
        a = -0.5 * ((r @ more.transpose(0, 2, 1)) ** 2).sum(-1) - ll
        lo, hi = E.LO[E.CS2], E.HI[E.CS2]
        return (
            jax.nn.logsumexp(a, axis=1) - jnp.log(E.PARTICLES),
            done,
            jnp.quantile(lo + (hi - lo) * u[:, E.CS2], F([0.16, 0.5, 0.84])),
            depth(u[jnp.argmax(ll)]),
        )

    near_cov = np.load(E.HERE / "setup_mie.npz")["cov"][np.ix_(near, near)]
    for s in sets:
        for scale in (1.0, 1.4):
            t = table(s)
            y = np.r_[np.load(E.HERE / "setup_mie.npz")["y"][near], t[:, 1]]
            cov = np.zeros((use.size, use.size))
            cov[:n_near, :n_near] = near_cov
            cov[range(n_near, use.size), range(n_near, use.size)] = (t[:, 2] * scale) ** 2
            w, c0 = white(cov, k)
            parts = [k | h, *[k | (h & (np.arange(h.size) != i)) for i in np.flatnonzero(h)]]
            more = [white(cov, q) for q in parts]
            res = []
            for cs2 in (True, False):
                lp, done, amount, best = run(F(y), w, jnp.stack([m[0] for m in more]), cs2, jax.random.key(3))
                assert bool(done)
                res.append((np.asarray(lp, float), np.asarray(amount).round(2).tolist()))
            diff = (res[0][0] - res[1][0]).round(2).tolist()
            out[f"{s} x{scale}"] = {
                "hidden_um": wl[h].tolist(),
                "score": diff[0],
                "without_each": diff[1:],
                "cs2": res[0][1],
            }
            print(
                s,
                f"errors x{scale}: hidden {wl[h].round(2).tolist()} score {diff[0]}; each bin left out {diff[1:]}; CS2 from the rest {res[0][1]}",
                flush=True,
            )
(E.HERE / "fine_score.json").write_text(json.dumps(out, indent=1))
print("FINE SCORE DONE")
