"""Solve the rows of the end-of-run cold spot-check of a saved posterior, one batch per seed, and save every row.

Usage (from the vulcan-retrieval root, on a GPU node):
    python scratch/cold_check/cold_check.py SPEC RUN_DIR OUT_DIR SEED [SEED ...] [--no-solve]
Each seed draws the rows as the spot-check does: one cold batch less the capped rows, by posterior weight, then up
to 100 of the warm rows that the run rejected at the step cap. Only the solves happen here, on the code that made
the run; the statistic is computed from the saved rows.
"""

import argparse
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

SINGLE_THREAD = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"


def main():
    """Solve the cold rows for each seed given on the command line and save them; return 0."""
    ap = argparse.ArgumentParser()
    ap.add_argument("spec")
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("out_dir", type=Path)
    ap.add_argument("seeds", type=int, nargs="+")
    ap.add_argument("--no-solve", action="store_true", help="build on CPU and check the draw and the row mapping only")
    args = ap.parse_args()

    from retrieval_framework import config_schema as C, constants
    from retrieval_framework.nautilus_report import weights
    from retrieval_framework.run_nautilus import lanes_and_batch
    from retrieval_framework.run_setup import export_runtime, load_spec, set_observations
    from retrieval_framework.warm_checks import _rejected_at_cap

    spec = load_spec(args.spec)
    cfg = spec.cfg
    _, n_batch = lanes_and_batch(spec)
    runtime = spec.runtime
    if args.no_solve:
        runtime = replace(runtime, solver="fast", xla_flags=SINGLE_THREAD, gpu_memory_fraction=None, bt_buffers=None)
    export_runtime(runtime)
    C.export_network(cfg)
    import jax

    from retrieval_framework import chunks, pipeline as P

    pipe = P.build_pipeline(cfg)
    set_observations(cfg, pipe, P)
    names = list(pipe.names)

    with np.load(args.run_dir / "nautilus_posterior.npz") as post:
        u, log_l, theta = (np.asarray(post[k], np.float64) for k in ("u", "log_l", "theta"))
        w = weights(post["log_w"])
        assert [str(n) for n in post["param_names"]] == names, (list(post["param_names"]), names)
    capped_all = _rejected_at_cap(args.run_dir / "rejected", u.shape[1])
    n_capped = min(constants.SPOT_CHECK_REJECTED_ROWS, len(capped_all))
    cold = None if args.no_solve else pipe.fwd.rt.jit(pipe._make_batch_eval("cold"))
    args.out_dir.mkdir(parents=True, exist_ok=True)

    for seed in args.seeds:
        rng = np.random.default_rng(seed + 3)
        idx = rng.choice(len(w), size=max(constants.SPOT_CHECK_POSTERIOR_ROWS, n_batch - n_capped), p=w)
        capped = capped_all[rng.choice(len(capped_all), size=n_capped, replace=False)]
        Z = np.concatenate([1.0 / (1.0 + np.exp(-u[idx])), capped])
        assert len(Z) <= n_batch, (len(Z), n_batch)

        # The mapping is right when the pipeline returns the run's own theta for the posterior rows.
        _, Uj, tp_in, _ = chunks.pad(pipe, Z, n_batch)
        th = np.asarray(jax.device_get(pipe.theta_batch(Uj)), np.float64)[: len(idx)]
        err = np.max(np.abs(th - theta[idx]) / np.maximum(np.abs(theta[idx]), 1.0))
        print(
            f"seed {seed}: {len(idx)} posterior rows ({len(np.unique(idx))} distinct) and {len(capped)} capped rows "
            f"of batch {n_batch}; theta mapping max rel err {err:.2e}; in window {int(tp_in[: len(idx)].sum())}",
            flush=True,
        )
        assert err < 1e-9, err
        if args.no_solve:
            continue

        t0 = time.time()
        L, frozen = chunks.cold_log_l(pipe, cold, n_batch, Z)
        l_cold = L[: len(idx)]
        ok = np.isfinite(l_cold)
        print(
            f"seed {seed}: cold batch {time.time() - t0:.0f} s; certified cold {int(ok.sum())} of {len(idx)}; "
            f"frozen {int(frozen[: len(idx)].sum())}; "
            f"median L_cold - L_run {np.median((l_cold - log_l[idx])[ok]):+.3f}",
            flush=True,
        )
        np.savez(
            args.out_dir / f"rows_seed{seed}.npz",
            posterior_index=idx,
            log_l_run=log_l[idx],
            log_l_cold=l_cold,
            frozen=frozen[: len(idx)],
            rejected_z=capped,
            rejected_log_l_cold=L[len(idx) :],
            theta=theta[idx],
            param_names=np.array(names),
            seed=seed,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
