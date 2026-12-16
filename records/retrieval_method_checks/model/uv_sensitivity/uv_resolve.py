"""Re-solve weighted posterior rows of a finished run cold under a spec (another UV file), one slice per process.

    python scratch/paper_tests/uv_sensitivity/uv_resolve.py <spec.yaml> <run dir> <n draws> <lo:hi> <out.npz>

Run from the vulcan-retrieval root. The rows are drawn by weight with seed 0, so every process sees the same set and
takes its slice. Saved: the run's warm log L, the cold log L under the spec, the certificate and the binned depth.
"""

import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path.cwd() / "validation"))
import e2e_check as E  # noqa: E402


def main():
    """Re-solve one slice of the weighted posterior rows cold under the spec and save the results to an npz."""
    spec_path, run, n, sl, out = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
    t0 = time.time()
    from retrieval_framework.run_setup import load_spec, set_observations

    spec = load_spec(spec_path)
    E._set_environment(spec, "solo_cpu")
    from retrieval_framework.config_schema import export_network

    export_network(spec.cfg)
    from vulcan_forward import vulcan_chem  # noqa: F401  (import order)
    import jax.numpy as jnp
    from retrieval_framework import pipeline as P
    from retrieval_framework.nautilus_report import weights

    pipe = P.build_pipeline(spec.cfg)
    set_observations(spec.cfg, pipe, P)
    post = np.load(run / "nautilus_posterior.npz")
    if list(post["param_names"]) != list(pipe.names):
        raise RuntimeError(f"posterior parameters {list(post['param_names'])} are not the spec's {list(pipe.names)}")
    w = weights(post["log_w"])
    idx = np.random.default_rng(0).choice(len(w), size=n, p=w)
    lo, hi = (int(x) for x in sl.split(":"))
    idx = idx[lo:hi]
    U = jnp.asarray(np.array(post["u"][idx], np.float64), pipe.dtype)
    L, Y, acc, ok = E._solve_rows(pipe, U, True)
    mu = np.asarray(pipe.observed_depth_from_y_jit(Y, pipe.theta_batch(U)), np.float64)
    np.savez(
        out,
        post_row=idx,
        logL=np.asarray(L, np.float64),
        logL_run=post["log_l"][idx],
        ok=np.asarray(ok),
        acc=np.asarray(acc),
        mu=mu,
        seconds=time.time() - t0,
    )
    print(out, np.asarray(ok).tolist(), (np.asarray(L) - post["log_l"][idx]).round(3).tolist(), round(time.time() - t0))


if __name__ == "__main__":
    main()
