"""Two-stage against cold on the current 100 bar TOI-1130b model, at an fb draw's theta.

python scratch/start_dependence/r3b_100bar.py TASK ROUTE OUT
ROUTE: s1s2 (stage 1 at baseline composition from its equilibrium start, then stage 2 to the draw) or cold.
Uses runs/survey/toi1130b_all.yaml as it stands (vulcan3 config toi1130b_survey.yaml) and the live engine.
"""

import glob
import json
import sys
import time
from dataclasses import replace

import numpy as np

SINGLE_THREAD = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"


def main():
    """Solve one draw by the chosen route, compute its spectrum and log L, save them to OUT, and return 0."""
    task, route, out = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    from retrieval_framework.run_setup import export_runtime, load_spec

    spec = load_spec("runs/survey/toi1130b_all.yaml")
    export_runtime(
        replace(spec.runtime, solver="fast", xla_flags=SINGLE_THREAD, gpu_memory_fraction=None, bt_buffers=None)
    )
    from retrieval_framework import pipeline as PL

    pipe = PL.build_pipeline(spec.cfg)
    PL.load_real_into_pipe(pipe)
    import jax
    import jax.numpy as jnp

    fwd, chem, nct = pipe.fwd, pipe.fwd.chem, pipe.n_chem_tp
    assert nct == 8, nct
    fb = np.load(glob.glob(f"scratch/co_fix/fb/{task:02d}_*.npz")[0])
    t = json.loads(str(fb["task"]))
    col = np.load(f"scratch/co_fix/cols/{t['col']}.npz")
    th_np = np.concatenate([[t["lnZ"], t["c_o"], float(col["lnKzz"]), t["s_o"]], col["tp"]])
    th = jnp.asarray(th_np)
    m = chem.warm_start_ok.__self__
    T = np.asarray(m.tp_eval(jnp.asarray(col["tp"]), jnp.asarray(chem.p_bar)))
    print(f"{t['col']} T range {T.min():.0f}-{T.max():.0f} K on nz {chem.nz}, p {chem.p_bar[0]:.0e} bar", flush=True)

    def diag(final):
        cd = m.conv_diag(final)
        return {
            "cert": cd.conv_normal,
            "accept": final.accept_count,
            "t": final.t,
            "dt": final.dt,
            "longdy": final.longdy,
            "reason": final.termination_reason,
        }

    run_cold = jax.jit(lambda th: (lambda f: (f[0].y, diag(f[0])))(chem.run_diag(th)))
    run_warm = jax.jit(
        lambda th, y: (lambda f: (f[0].y, diag(f[0])))(
            chem.run_diag(th, warm_y=y, lnZ_ref=0.0, c_o_ref=0.0, s_o_ref=0.0)
        )
    )
    res = {
        "theta": th_np,
        "task": json.dumps(t),
        "p_bar": np.asarray(chem.p_bar),
        "T": T,
        "species": json.dumps({k: int(v) for k, v in chem.sidx.items()}),
    }
    t0 = time.time()
    if route == "s1s2":
        th1 = th.at[0].set(0.0).at[1].set(0.0).at[3].set(0.0)
        y1, d1 = jax.device_get(run_cold(th1))
        res.update(y1=y1, **{f"s1_{k}": np.asarray(v) for k, v in d1.items()})
        print("stage 1", {k: float(v) for k, v in d1.items()}, f"{time.time() - t0:.0f}s", flush=True)
        if not bool(d1["cert"]):
            np.savez(out, **res)
            return 0
        if not bool(chem.warm_start_ok(th, jnp.asarray(y1), 0.0, 0.0, 0.0)):
            print("stage-2 start not physical", flush=True)
            np.savez(out, **res)
            return 0
        y, d = jax.device_get(run_warm(th, jnp.asarray(y1)))
    else:
        y, d = jax.device_get(run_cold(th))
    res.update(y=y, **{k: np.asarray(v) for k, v in d.items()}, wall_s=time.time() - t0)
    np.savez(out, **res)
    print(route, {k: float(v) for k, v in d.items()}, f"{time.time() - t0:.0f}s", flush=True)

    u = np.full(pipe.n_dim, 0.5)
    u[pipe._cloud_lo : pipe._cloud_lo + pipe.n_cloud] = 0.0
    tf = np.array(pipe.theta_from_u(jnp.asarray(u)), np.float64)
    tf[:nct] = th_np
    tf[pipe.lnR0_idx] = 0.0
    tf = jnp.asarray(tf)
    depth = np.asarray(fwd.rt_depth(fwd.aux_from_y(jnp.asarray(y), tf[:nct]), *pipe.rt_args(tf)), np.float64)
    res.update(
        depth=depth,
        wl_um=np.asarray(fwd.wl_um, np.float64),
        logl=float(pipe._rt_val((fwd.aux_from_y(jnp.asarray(y), tf[:nct]), tf))[0]),
    )
    np.savez(out, **res)
    return 0


if __name__ == "__main__":
    sys.exit(main())
