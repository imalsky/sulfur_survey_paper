"""Can a planet's data tell S/O 0.1x, 1x and 10x apart? Three cold solves at one state, compared on the real bins.

    python scratch/paper_tests/so_recovery/so_contrast.py runs/survey/<name>.yaml <out.json> [rank]

Run from the vulcan-retrieval root. The state is the prior midpoint (u = 0), or, when its T-P leaves the window, the
in-window prior draw nearest it; with rank n > 0, the n-th nearest in-window prior draw instead. Only S/O changes
between the three solves. The contrast between two spectra is
chi2 = sum ((mu_a - mu_b) / sigma)^2 after removing each instrument group's weighted mean difference, since the radius
and the group offsets are free in the fit and absorb a constant shift. It is a necessary condition, not a recovery:
the other parameters are held at the state, so a trade (S/O against metallicity) is not allowed to absorb it. The
spectra are computed twice from the same columns: with the state's cloud, and clear (every cloud amount at its
prior floor), since cloud is RT-only.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path.cwd() / "validation"))
import e2e_check as E  # noqa: E402

SO_FACTORS = (0.1, 1.0, 10.0)
CLOUD_AMOUNTS = ("log10kappa_cloud", "log10X_mie")


def contrast(da, db, sigma, group):
    """Return chi2 of the spectra da and db after removing each group's weighted mean difference, and the worst bin."""
    d = (da - db) / sigma
    w = 1.0 / sigma**2
    out = 0.0
    for g in np.unique(group):
        m = group == g
        shift = np.sum(w[m] * (da[m] - db[m])) / np.sum(w[m])
        out += float(np.sum(((da[m] - db[m] - shift) / sigma[m]) ** 2))
    return out, float(np.max(np.abs(d)))


def main():
    """Solve three S/O values at one state, write the chi2 contrasts of each spectrum pair to a JSON file."""
    spec_path, out_path = sys.argv[1], Path(sys.argv[2])
    rank = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    t0 = time.time()
    from retrieval_framework.run_setup import load_spec, set_observations

    spec = load_spec(spec_path)
    E._set_environment(spec, "solo_cpu")
    from retrieval_framework.config_schema import export_network

    export_network(spec.cfg)
    from vulcan_forward import vulcan_chem  # noqa: F401  (import order)
    import jax
    import jax.numpy as jnp
    from retrieval_framework import pipeline as P

    pipe = P.build_pipeline(spec.cfg)
    set_observations(spec.cfg, pipe, P)
    names = list(pipe.names)
    u0 = np.zeros(len(names))
    if rank > 0 or not bool(pipe.tp_valid(pipe.theta_from_u(jnp.asarray(u0, pipe.dtype)))):
        U = np.asarray(pipe.sample_prior_u(jax.random.PRNGKey(0), 64), np.float64)
        u0 = U[np.argsort((U**2).sum(axis=1))[max(rank - 1, 0)]]
    lo, hi = spec.cfg.prior_s_o
    k = names.index("s_o")
    rows = []
    for f in SO_FACTORS:
        z = (np.log(f) - lo) / (hi - lo)
        u = u0.copy()
        u[k] = np.log(z) - np.log1p(-z)
        rows.append(u)
    U = jnp.asarray(np.array(rows), pipe.dtype)
    L, Y, acc, ok = E._solve_rows(pipe, U, True)
    theta = np.array(pipe.theta_batch(U), np.float64)
    clear = theta.copy()
    for c in CLOUD_AMOUNTS:
        if c in names:
            clear[:, names.index(c)] = float(pipe.theta_from_u(jnp.full(len(names), -30.0, pipe.dtype))[names.index(c)])
    sigma = np.asarray(pipe.obs["sigma"], np.float64)
    group = np.asarray(pipe.obs["group"]).astype(str)
    res = {
        "spec": spec_path,
        "rank": rank,
        "names": names,
        "state": dict(zip(names, theta[1].tolist())),
        "so_factors": SO_FACTORS,
        "certified": np.asarray(ok).tolist(),
        "accepted_steps": np.asarray(acc).tolist(),
        "n_bin": int(sigma.size),
        "groups": sorted(set(group.tolist())),
    }
    for label, th in (("state_cloud", theta), ("clear", clear)):
        mu = np.asarray(pipe.observed_depth_from_y_jit(Y, jnp.asarray(th, pipe.dtype)), np.float64)
        res[label] = {}
        for a, b in ((0, 1), (1, 2), (0, 2)):
            if not (bool(ok[a]) and bool(ok[b])):
                res[label][f"{SO_FACTORS[a]:g}x_vs_{SO_FACTORS[b]:g}x"] = None
                continue
            chi2, worst = contrast(mu[a], mu[b], sigma, group)
            res[label][f"{SO_FACTORS[a]:g}x_vs_{SO_FACTORS[b]:g}x"] = {"chi2": chi2, "worst_bin_sigma": worst}
    res["seconds"] = time.time() - t0
    out_path.write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ("spec", "certified", "state_cloud", "clear", "seconds")}))


if __name__ == "__main__":
    main()
