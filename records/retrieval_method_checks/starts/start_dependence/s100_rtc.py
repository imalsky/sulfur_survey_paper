"""Misfit-free spectral distance of the two routes, and spectra and log L of the continued columns, for one draw.

python scratch/start_dependence/s100_rtc.py SPEC IDX
Writes s100/<name>_<idx>_rtc.npz: binned depths mu (observed bins) of the certified pair and of each available *_cont
column at the rt step's lnR0, the observed sigma, and 0.5 sum((mu_a - mu_b) / sigma)^2 for each pair.
"""

import os
import sys

import numpy as np

import s100


def main():
    """Compute and save the spectral distances between the routes of one draw, and print them."""
    spec_path, idx = sys.argv[1], int(sys.argv[2])
    pipe = s100.build(spec_path)
    import jax.numpy as jnp

    name, theta = s100.draw(pipe, spec_path, idx)
    fwd, nct = pipe.fwd, pipe.n_chem_tp
    r = np.load(f"{s100.OUT}/{name}_{idx}_rt.npz")
    t = theta.copy()
    t[pipe.lnR0_idx] = float(r["lnR0"])
    t = jnp.asarray(t)
    sig = np.asarray(pipe.obs_sigma, np.float64)
    mu = {k: np.asarray(pipe._mu_from_depth(jnp.asarray(r[f"depth_{k}"]), t), np.float64) for k in ("s1s2", "cold")}
    out = {"sigma": sig}
    for route in ("s1s2", "cold"):
        f = s100.tag(name, idx, f"{route}_cont")
        if os.path.exists(f):
            y = jnp.asarray(np.load(f)["y"])
            aux = fwd.aux_from_y(y, t[:nct])
            mu[f"{route}_cont"] = np.asarray(pipe._mu_from_depth(fwd.rt_depth(aux, *pipe.rt_args(t)), t), np.float64)
            out[f"logl_{route}_cont"] = float(pipe._rt_val((aux, t))[0])
    keys = list(mu)
    for i, a in enumerate(keys):
        out[f"mu_{a}"] = mu[a]
        for b in keys[i + 1 :]:
            out[f"chi_{a}__{b}"] = 0.5 * float(np.sum(((mu[a] - mu[b]) / sig) ** 2))
    np.savez(f"{s100.OUT}/{name}_{idx}_rtc.npz", **out)
    print(name, idx, {k: round(v, 3) for k, v in out.items() if k.startswith(("chi", "logl"))}, flush=True)


if __name__ == "__main__":
    main()
