"""Spectra and log L of the continued columns against the two certified ones, one planet per process.

python scratch/start_dependence/spec_eval_eager.py SPEC OUT_TXT NPZ [NPZ ...]
Each NPZ is a cont.py output; columns of one fb task share its theta and the fb run's fitted lnR0.
Prints, per column: R100 depth at 3.0 um, max |d| over 1-5 um and d ln L, all against the two-stage column.
As spec_eval.py, but without jit.
"""

import glob
import json
import sys
from dataclasses import replace

import numpy as np

SINGLE_THREAD = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"


def main():
    """Print and save the R100 depth and log L of each continued column against the two-stage column; return 0."""
    spec_path, out_txt, files = sys.argv[1], sys.argv[2], sys.argv[3:]
    from retrieval_framework.run_setup import export_runtime, load_spec

    spec = load_spec(spec_path)
    export_runtime(
        replace(spec.runtime, solver="fast", xla_flags=SINGLE_THREAD, gpu_memory_fraction=None, bt_buffers=None)
    )
    from retrieval_framework import pipeline as PL

    pipe = PL.build_pipeline(spec.cfg)
    PL.load_real_into_pipe(pipe)
    import jax
    import jax.numpy as jnp

    fwd, nct = pipe.fwd, pipe.n_chem_tp
    u = np.full(pipe.n_dim, 0.5)
    u[pipe._cloud_lo : pipe._cloud_lo + pipe.n_cloud] = 0.0
    theta_base = np.asarray(pipe.theta_from_u(jnp.asarray(u)), np.float64)

    def full_theta(th_chem, lnR0):
        t = theta_base.copy()
        t[:nct] = th_chem
        t[pipe.lnR0_idx] = lnR0
        return jnp.asarray(t)

    depth_j = lambda y, th: fwd.rt_depth(fwd.aux_from_y(y, th[:nct]), *pipe.rt_args(th))
    logl_j = lambda y, th: pipe._rt_val((fwd.aux_from_y(y, th[:nct]), th))[0]

    wl = np.asarray(fwd.wl_um, np.float64)
    n_r100 = int(np.floor(np.log(5.0) / np.log(1.0 + 1.0 / 100.0)))
    edges = 1.0 * (1.0 + 1.0 / 100.0) ** np.arange(n_r100 + 1)
    which = np.digitize(wl, edges) - 1
    k3 = int(np.floor(np.log(3.0) / np.log(1.01)))

    def r100(depth):
        depth = np.asarray(depth, np.float64)
        return np.array([depth[which == k].mean() if np.any(which == k) else np.nan for k in range(n_r100)])

    lines = []
    by_task = {}
    for f in files:
        by_task.setdefault(json.loads(str(np.load(f)["task"]))["col"], []).append(f)
    for col, fs in by_task.items():
        d0 = np.load(fs[0])
        t = json.loads(str(d0["task"]))
        fb = np.load(glob.glob(f"scratch/co_fix/fb/*_{col}.npz")[-1])
        if json.loads(str(fb["task"])) != t:
            fb = [
                np.load(g)
                for g in glob.glob(f"scratch/co_fix/fb/*_{col}.npz")
                if json.loads(str(np.load(g)["task"])) == t
            ][0]
        th = full_theta(d0["theta"], float(fb["lnR0"]))
        ref = r100(depth_j(jnp.asarray(fb["y2"]), th))
        l_ref = float(logl_j(jnp.asarray(fb["y2"]), th))
        lines.append(
            f"{col} lnR0 {float(fb['lnR0']):+.4f}; reference = certified two-stage column: R100(3.0 um) "
            f"{ref[k3] * 1e6:.1f} ppm, ln L {l_ref:.2f}"
        )

        def row(name, y):
            r = r100(depth_j(jnp.asarray(y), th))
            dl = float(logl_j(jnp.asarray(y), th)) - l_ref
            lines.append(
                f"  {name:34s} d(3.0um) {(r[k3] - ref[k3]) * 1e6:+8.2f} ppm  max|d| 1-5um "
                f"{np.nanmax(np.abs(r - ref)) * 1e6:7.2f} ppm  d ln L {dl:+9.3f}"
            )

        row("certified cold column", fb["ycold"])
        for f in fs:
            d = np.load(f)
            tag = f.split("/")[-1].removesuffix(".npz")
            for j in range(0, len(d["t_evo"]), max(1, len(d["t_evo"]) // 4)):
                row(f"{tag} evo t={d['t_evo'][j]:.2e}s", d["y_evo"][j])
            row(f"{tag} final t={float(d['t']):.2e}s", d["y_final"])
        print("\n".join(lines), flush=True)
    open(out_txt, "w").write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
