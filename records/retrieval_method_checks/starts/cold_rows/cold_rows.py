"""Solve the failed spot check's own posterior rows cold, with copies at lower Tint, and save every row's result.

Usage (from the vulcan-retrieval root, on a GPU node):
    python scratch/cold_rows/cold_rows.py scratch/cold_rows/wasp39b_all_tint100.yaml RUN_DIR OUT.npz [--no-solve]
The spec is the run's spec with the Tint prior widened to 100 K, so rows below the run's 200 K floor map into the
unit cube. The rows are the spot check's own draw (seed + 3, by weight) from RUN_DIR's posterior. All rows go through
one padded batch of the run's cold evaluator, as `chunks.cold_log_l` does it.
"""

import argparse
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

TINT_COPIES_K = (175.0, 150.0, 125.0, 100.0)
SINGLE_THREAD = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"


def main():
    """Solve the spot-check rows cold at the run's Tint and at each lower Tint, save them, and return 0."""
    ap = argparse.ArgumentParser()
    ap.add_argument("spec")
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--no-solve", action="store_true", help="build on CPU and check the row mapping only")
    args = ap.parse_args()

    from retrieval_framework import config_schema as C, constants
    from retrieval_framework.nautilus_report import weights
    from retrieval_framework.run_nautilus import lanes_and_batch, nautilus_settings
    from retrieval_framework.run_setup import export_runtime, load_spec, set_observations

    spec = load_spec(args.spec)
    cfg = spec.cfg
    _, n_batch = lanes_and_batch(spec)
    seed = nautilus_settings(spec).seed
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
    idx = np.random.default_rng(seed + 3).choice(len(w), size=constants.SPOT_CHECK_POSTERIOR_ROWS, p=w)
    j = names.index("Tint")
    lo, hi = pipe.param_prior_lo[j], pipe.param_prior_hi[j]
    assert (lo, hi) == (100.0, 700.0), (lo, hi)
    z0 = 1.0 / (1.0 + np.exp(-u[idx]))
    blocks, tint = [], []
    for t in (None, *TINT_COPIES_K):
        z = z0.copy()
        z[:, j] = np.clip(((theta[idx, j] if t is None else t) - lo) / (hi - lo), 1e-9, 1.0 - 1e-9)  # a finite logit
        blocks.append(z)
        tint.append(theta[idx, j] if t is None else np.full(len(idx), t))
    Z, tint = np.concatenate(blocks), np.concatenate(tint)
    assert len(Z) <= n_batch, (len(Z), n_batch)

    # The mapping is right when the pipeline returns the run's own theta, with only Tint moved.
    Zc, Uj, tp_in, act = chunks.pad(pipe, Z, n_batch)
    th = np.asarray(jax.device_get(pipe.theta_batch(Uj)), np.float64)[: len(Z)]
    want = np.tile(theta[idx], (len(blocks), 1))
    want[:, j] = tint
    err = np.max(np.abs(th - want) / np.maximum(np.abs(want), 1.0))
    print(
        f"rows {len(Z)} of batch {n_batch}; theta mapping max rel err {err:.2e}; in window "
        f"{[int(tp_in[k * len(idx) : (k + 1) * len(idx)].sum()) for k in range(len(blocks))]} of {len(idx)} per block",
        flush=True,
    )
    assert err < 1e-7, err  # the clip moves a row at the floor by 6e-9
    if args.no_solve:
        return 0

    cold = pipe.fwd.rt.jit(pipe._make_batch_eval("cold"))
    Y0, refs0 = P._blank_state(pipe, n_batch)
    t0 = time.time()
    L, _, _, st = cold(Uj, Y0, refs0, act)
    L, acc, rej = chunks.verdict(pipe, Zc, len(Z), tp_in, L, st, abort_on_frozen=False)
    reason = np.asarray(jax.device_get(st.reason))[: len(Z)]
    frozen = reason == constants.TERM_DT_MIN_FROZEN
    print(f"cold batch {time.time() - t0:.0f} s", flush=True)
    np.savez(
        args.out,
        idx=np.tile(idx, len(blocks)),
        theta=th,
        tint=tint,
        block=np.repeat(np.arange(len(blocks)), len(idx)),
        log_l_run=np.tile(log_l[idx], len(blocks)),
        log_l_cold=np.where(rej.dead | frozen, -np.inf, L),
        log_l_raw=L,
        accept=acc,
        reject_code=np.where(rej.dead, rej.code(), -1),
        frozen=frozen,
        reason=reason,
        tp_in=tp_in[: len(Z)],
        param_names=np.array(names),
        seed=seed,
    )
    for k, t in enumerate((None, *TINT_COPIES_K)):
        s = slice(k * len(idx), (k + 1) * len(idx))
        ok = np.isfinite(np.where(rej.dead | frozen, -np.inf, L)[s])
        d = (L[s] - log_l[idx])[ok]
        print(
            f"Tint {'run' if t is None else t}: certified cold {int(ok.sum())} of {len(idx)}; "
            f"frozen {int(frozen[s].sum())}; "
            f"median L_cold - L_run {np.median(d) if d.size else float('nan'):+.3f}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
