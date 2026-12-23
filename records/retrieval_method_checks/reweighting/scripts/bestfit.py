"""Best fit of a planet with no star term, with cool spots and with hot regions, by least squares with new chemistry.

    python bestfit.py NAME RUN_COPY DATA_DIR N_ITER      from the vulcan-retrieval root, on a GPU

For a run whose saved rows do not reach the corrected spectra's best fit. Chi-square alone, no prior but its box. Each start is
one saved row and one star case. The cloud, the star term, lnR0 and the offsets need no chemistry and are fitted first; then
every iteration takes each start's Jacobian by finite differences (one certified solve per chemistry or T-P parameter),
tries one step per damping value and refits the cloud and the star. Every visit has its own cover, all share one temperature.
The NIRISS bin with the helium line is left out. Writes bestfit/<key>/it<k>.npz; restarts from the files it finds.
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
import spots as S
from scipy.optimize import lsq_linear
from scipy.special import ndtr, ndtri

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "exact"))
from exact_spectra import DLNR0, write_bins  # noqa: E402

LANES, N_BATCH, RT_CHUNK = int(os.environ.get("LANES", "142")), 284, 8  # the card holds 142 lanes with room for the spectra
N_POOL, N_START, STEP, X_MAX = 40, 8, 0.1, 3.5  # rows refitted and starts kept per case; Jacobian step and box, normal coordinates
DAMP = 10.0 ** np.arange(-1, 4.6, 0.5)  # damping of a step, chi-square per squared normal unit
HELIUM_UM, F_UNIT, T_UNIT, F_MAX = 1.0833, 0.05, 500.0, 0.3
CASES = {"none": None, "cool": (0.045, -980.0), "hot": (0.04, 400.0)}  # first cover and temperature against the star, K


def main():
    name, copy, data, n_iter = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4])
    key = name.split("_")[0]
    out = HERE / "bestfit" / os.environ.get("TAG", key)
    out.mkdir(parents=True, exist_ok=True)
    run, _ = spotcube.load(name, Namespace(data=data, add=[], soss=True))
    helium = (run.g == "NIRISS") & (run.obs["wl_lo"] < HELIUM_UM) & (run.obs["wl_hi"] > HELIUM_UM)
    w = np.where(helium, 0.0, 1.0 / run.sig)
    d = run.d
    offs = np.stack([(run.g == g).astype(float) for g in run.groups if g != run.ref], 1)
    visits = list(dict.fromkeys(run.visits))
    visit = np.array([visits.index(S.VISITS.get(g, g)) for g in run.g])
    from retrieval_framework import stellar

    grid = stellar.load_grid(stellar.grid_path())
    teff, logg, _ = S.HOSTS[key]
    log_s = S.bin_log_s(grid, run.obs, logg)
    star = lambda t: np.array([np.interp(t, grid.teff_k, c) for c in log_s.T])  # noqa: E731
    nv = len(visits)
    t_lo = (grid.teff_k[0] + 10 - teff) / T_UNIT

    def eps(s):
        """Return the star term per bin at covers s[:nv] * F_UNIT and temperature teff + s[nv] * T_UNIT; None is no star term."""
        if s is None:
            return np.ones(len(d))
        return 1 / (1 - F_UNIT * s[visit] * (1 - np.exp(star(teff + T_UNIT * s[nv]) - star(teff))))

    def profile(mu, h, e):
        """Return lnR0's step, the model, its tangents to lnR0 and the offsets and the residuals, both over the errors."""
        x = -0.5 * np.log(np.average(e, weights=w**2))
        for _ in range(5):
            f = e * np.exp(2 * x)
            m = f * (mu + x * h)
            a = np.column_stack([2 * m + f * h, offs]) * w[:, None]
            q = np.linalg.lstsq(a, (d - m) * w, rcond=None)[0]
            x += q[0]
        m = e * np.exp(2 * x) * (mu + x * h)
        q = np.linalg.lstsq(offs * w[:, None], (d - m) * w, rcond=None)[0]
        return x, m, a, (d - m - offs @ q) * w, q

    def star_columns(m, s):
        """Return the model's change per unit of each star parameter, over the errors."""
        if s is None:
            return np.zeros((len(d), 0))
        cols, e0 = [], eps(s)
        for k in range(nv + 1):
            t = s.copy()
            step = 0.01 if t[k] < 1 else -0.01
            t[k] += step
            cols.append(m * w * (eps(t) / e0 - 1) / step)
        return np.stack(cols, 1)

    def bounds(x, s, case):
        """Return the box of a step in the normal coordinates and the star parameters."""
        lo, hi = np.maximum(-X_MAX - x, -1.0), np.minimum(X_MAX - x, 1.0)
        if s is not None:
            t = (t_lo, -0.2) if case == "cool" else (0.2, 0.2 * teff / T_UNIT)
            lo = np.concatenate([lo, np.maximum(np.append(np.zeros(nv), t[0]) - s, -1.0)])
            hi = np.concatenate([hi, np.minimum(np.append(np.full(nv, F_MAX / F_UNIT), t[1]) - s, 1.0)])
        return np.minimum(lo, -1e-9), np.maximum(hi, 1e-9)

    def step(jac, a, r, damp, box):
        """Return the damped least-squares step with lnR0 and the offsets projected out."""
        q, _ = np.linalg.qr(a)
        j = jac - q @ (q.T @ jac)
        return lsq_linear(np.vstack([j, np.sqrt(damp) * np.eye(j.shape[1])]), np.append(r, np.zeros(j.shape[1])), box).x

    c = json.loads((HERE / "runs" / name / "config.nas.json").read_text())
    from retrieval_framework import config_schema as C

    kw = {k: tuple(v) if isinstance(v, list) else v for k, v in c.items() if k in {g.name for g in fields(C.Config)}}
    kw.update(out_dir=out, obs_dir=write_bins(name, c), cold_lanes=LANES, smc_rt_chunk=RT_CHUNK, vulcan_cfg_name=str(copy / "vulcan_cfg.yaml"))
    cfg = C.Config(**kw)
    C.export_network(cfg)
    import combined as K
    import jax.numpy as jnp
    from retrieval_framework import pipeline as P
    from retrieval_framework.anchors import Anchors
    from retrieval_framework.run_nautilus import make_loglike

    pipe = P.build_pipeline(cfg)
    pipe.set_observations(run.obs["depth"], run.obs["sigma"])  # its own ln L only certifies
    rows = np.load(HERE / "runs" / name / "rows.npz")
    names, j0, k_chem = list(pipe.names), int(pipe.lnR0_idx), int(pipe.n_chem_tp)
    free = [i for i in range(len(names)) if i != j0]
    chem = [n for n, i in enumerate(free) if i < k_chem]
    rest = [n for n, i in enumerate(free) if i >= k_chem]
    print("visits", visits, "| chemistry and T-P", [names[free[n]] for n in chem], "| no new chemistry", [names[free[n]] for n in rest], flush=True)
    z_all = 1 / (1 + np.exp(-rows["u"]))
    span, lo = np.polyfit(z_all[:, j0], run.th[:, j0], 1)  # lnR0's uniform prior
    anchors = Anchors(out / "anchors", k_chem)
    anchors._append(z_all[:, :k_chem], rows["Y"], rows["refs"])
    loglike = make_loglike(pipe, N_BATCH, {}, anchors, batch_log=out / "batches.jsonl")

    def cube(x, r):
        """Return unit-cube points from normal coordinates and lnR0."""
        z = np.empty((len(x), len(names)))
        z[:, free] = ndtr(x)
        z[:, j0] = np.clip((r - lo) / span, 1e-6, 1 - 1e-6)
        return z

    def theta(x, r):
        z = cube(x, r)
        return np.array(pipe.theta_batch(jnp.asarray(np.log(z) - np.log1p(-z))), float)

    def depths(y, t, b=10):
        n = len(t)
        idx = [np.minimum(np.arange(i, i + b), n - 1) for i in range(0, n, b)]
        m = np.concatenate([np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(y[i]), jnp.asarray(t[i])), float) for i in idx])[:n]
        return K.moved(run, m)

    def tangent(y, t, mu):
        up = t.copy()
        up[:, j0] += DLNR0
        return (depths(y, up) - mu) / DLNR0 - 2 * mu

    def solve(x, r):
        """Return each point's certified column, NaN where it has none."""
        y = np.full((len(x), *rows["Y"].shape[1:]), np.nan)
        n0 = len(anchors.parts)
        ok = np.isfinite(loglike(cube(x, r)))
        new = np.concatenate(anchors.parts[n0:])
        if len(new) != ok.sum():
            raise RuntimeError(f"{ok.sum()} certified points but {len(new)} new columns")
        y[ok] = new
        return y

    def value(mu, h, s):
        """Return each start's chi-square and lnR0 step."""
        o = [profile(m, k, eps(t)) for m, k, t in zip(mu, h, s)]
        return np.array([(p[3] ** 2).sum() for p in o]), np.array([p[0] for p in o])

    def refit(st, n):
        """Fit cloud, mass, star, lnR0 and offsets of every start at its fixed column; returns the updated starts."""
        damp = np.full(len(st["x"]), 1.0)
        for _ in range(n):
            t = theta(st["x"], st["r"])
            up = np.repeat(st["x"], len(rest), 0)
            sign = np.where(st["x"][:, rest] < 0, STEP, -STEP)
            up[np.arange(len(up)), np.tile(rest, len(t))] += sign.ravel()
            per = depths(np.repeat(st["y"], len(rest), 0), theta(up, np.repeat(st["r"], len(rest)))).reshape(len(t), len(rest), -1)
            x, r, s = st["x"].copy(), st["r"].copy(), [None if v is None else v.copy() for v in st["s"]]
            for i in range(len(t)):
                e = eps(st["s"][i])
                dr, m, a, res, _ = profile(st["mu"][i], st["h"][i], e)
                j = np.hstack([((per[i] - st["mu"][i]) * e * np.exp(2 * dr) * w).T / sign[i], star_columns(m, st["s"][i])])
                blo, bhi = bounds(st["x"][i][rest], st["s"][i], st["case"][i])
                p = step(j, a, res, damp[i], (blo, bhi))
                x[i, rest] += p[: len(rest)]
                if s[i] is not None:
                    s[i] += p[len(rest):]
                r[i] += dr
            t = theta(x, r)
            mu = depths(st["y"], t)
            h = tangent(st["y"], t, mu)
            v, _ = value(mu, h, s)
            good = v < st["chi2"]
            damp = np.where(good, damp / 3, damp * 10)
            for i in np.flatnonzero(good):
                st["x"][i], st["r"][i], st["s"][i], st["mu"][i], st["h"][i], st["chi2"][i] = x[i], r[i], s[i], mu[i], h[i], v[i]
        return st

    def report(st, lab):
        for case in CASES:
            q = np.flatnonzero(np.array(st["case"]) == case)
            i = q[np.argmin(st["chi2"][q])]
            res = profile(st["mu"][i], st["h"][i], eps(st["s"][i]))[3]
            t = theta(st["x"][i: i + 1], st["r"][i: i + 1])[0]
            s = "" if st["s"][i] is None else f" | covers {np.round(100 * F_UNIT * st['s'][i][:nv], 1)} % at {teff + T_UNIT * st['s'][i][nv]:.0f} K"
            print(f"{lab} {case:4s} chi2 {st['chi2'][i]:.0f} (starts {np.sort(st['chi2'][q]).round(0)}) "
                  + " ".join(f"{g} {(res[run.g == g] ** 2).sum():.0f}/{(w[run.g == g] > 0).sum()}" for g in run.groups)
                  + " | " + " ".join(f"{n} {v:.2f}" for n, v in zip(names, t)) + s, flush=True)

    def save(st, path):
        s = np.stack([np.full(nv + 1, np.nan) if v is None else v for v in st["s"]])
        with path.open("wb") as fh:
            np.savez(fh, **{k: st[k] for k in ("x", "r", "y", "mu", "h", "chi2", "case")}, s=s, visits=visits, names=names)

    def load(path):
        f = dict(np.load(path))
        return {k: f[k] for k in ("x", "r", "y", "mu", "h", "chi2")} | {"case": [str(v) for v in f["case"]],
                "s": [None if np.isnan(v).any() else v for v in f["s"]]}

    first = out / "start.npz"
    if first.exists():
        st = load(first)
    else:
        x0 = np.clip(ndtri(z_all[:, free]), -X_MAX, X_MAX)
        st = {k: [] for k in ("x", "r", "y", "mu", "h", "chi2", "case", "s")}
        for case, v in CASES.items():
            s = None if v is None else np.append(np.full(nv, v[0] / F_UNIT), v[1] / T_UNIT)
            chi = value(run.mu, run.h, [s] * len(run.mu))[0]
            for i in np.argsort(np.where(np.isfinite(chi), chi, np.inf))[:N_POOL]:
                for k, u in zip(st, (x0[i], run.th[i, j0], rows["Y"][i], run.mu[i], run.h[i], chi[i], case, None if s is None else s.copy())):
                    st[k].append(u)
        st |= {k: np.array(st[k]) for k in ("x", "r", "y", "mu", "h", "chi2")}
        report(st, "saved rows ")
        t0 = time.time()
        st = refit(st, 8)
        report(st, f"cloud refit ({time.time() - t0:.0f} s)")
        keep = np.concatenate([q[np.argsort(st["chi2"][q])[:N_START]] for q in (np.flatnonzero(np.array(st["case"]) == c) for c in CASES)])
        st = {k: [v[i] for i in keep] if isinstance(v, list) else v[keep] for k, v in st.items()}
        save(st, first)

    for it in range(n_iter):
        path = out / f"it{it}.npz"
        if path.exists():
            st = load(path)
            continue
        t0, n = time.time(), len(st["x"])
        up = np.repeat(st["x"], len(chem), 0)
        sign = np.where(st["x"][:, chem] < 0, STEP, -STEP)
        up[np.arange(len(up)), np.tile(chem, n)] += sign.ravel()
        r = np.repeat(st["r"], len(chem))
        y = solve(up, r)
        t1 = time.time()
        per = depths(np.nan_to_num(y), theta(up, r)).reshape(n, len(chem), -1)
        per[~np.isfinite(y).all((1, 2)).reshape(n, len(chem))] = np.nan
        ur = np.repeat(st["x"], len(rest), 0)
        sr = np.where(st["x"][:, rest] < 0, STEP, -STEP)
        ur[np.arange(len(ur)), np.tile(rest, n)] += sr.ravel()
        per_r = depths(np.repeat(st["y"], len(rest), 0), theta(ur, np.repeat(st["r"], len(rest)))).reshape(n, len(rest), -1)
        tx, tr, ts = [], [], []
        for i in range(n):
            e = eps(st["s"][i])
            dr, m, a, res, _ = profile(st["mu"][i], st["h"][i], e)
            f = e * np.exp(2 * dr) * w
            j = np.zeros((len(d), len(free)))
            j[:, chem] = np.nan_to_num((per[i] - st["mu"][i]) * f).T / sign[i]  # an uncertified neighbour holds its parameter
            j[:, rest] = ((per_r[i] - st["mu"][i]) * f).T / sr[i]
            j = np.hstack([j, star_columns(m, st["s"][i])])
            box = bounds(st["x"][i], st["s"][i], st["case"][i])
            for g in DAMP:
                p = step(j, a, res, g, box)
                tx.append(st["x"][i] + p[: len(free)])
                ts.append(None if st["s"][i] is None else st["s"][i] + p[len(free):])
                tr.append(st["r"][i] + dr)
        tx, tr = np.array(tx), np.array(tr)
        y = solve(tx, tr)
        ok = np.isfinite(y).all((1, 2))
        t = theta(tx, tr)
        mu = depths(np.nan_to_num(y), t)
        h = tangent(np.nan_to_num(y), t, mu)
        chi = np.where(ok, value(np.where(ok[:, None], mu, 1.0), np.where(ok[:, None], h, 1.0), ts)[0], np.inf).reshape(n, len(DAMP))
        used = []
        for i, g in enumerate(np.argmin(chi, 1)):
            q = i * len(DAMP) + g
            used.append(DAMP[g] if chi[i, g] < st["chi2"][i] else np.nan)
            if chi[i, g] < st["chi2"][i]:
                st["x"][i], st["r"][i], st["s"][i], st["y"][i], st["mu"][i], st["h"][i], st["chi2"][i] = tx[q], tr[q], ts[q], y[q], mu[q], h[q], chi[i, g]
        st = refit(st, 3)
        save(st, path)
        print(f"iteration {it}: Jacobian {t1 - t0:.0f} s, all {time.time() - t0:.0f} s, trial steps certified {ok.sum()}/{len(ok)}, damping {np.round(used, 1)}", flush=True)
        report(st, f"it{it}")


if __name__ == "__main__":
    main()
