"""Redo stage 2 from the saved stage-1 column (refs 0, the draw's increments), with the run's time history.

Route s2 here starts from cols/<col>.npz y1, not the certified column.

python scratch/start_dependence/s2_redo.py SPEC VCFG TASK ROUTE OUT [--start NPZ]
SPEC: the extracted survey spec; VCFG: the vulcan3 config copy (forced count_min, save_evolution).
TASK: the fb index (scratch/co_fix/fb/<TASK>_*.npz). ROUTE: s2 (two-stage column), cold (cold column),
mid (log-space midpoint of the two), coldcheck (re-run the cold solve and compare with the saved column).
--start: continue from the final column of an earlier OUT npz instead.
"""

import argparse
import glob
import json
import subprocess
import sys
import time
from dataclasses import replace

import numpy as np

SINGLE_THREAD = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
TRACK = ("NH3", "HCN", "CH4", "N2", "H2O", "CO", "CO2", "H2S", "SO2")


# size-limit-ok: a one-off record script, kept whole as it ran
def main():
    """Continue the column of one task along the chosen route, save the result to OUT, and return 0."""
    ap = argparse.ArgumentParser()
    ap.add_argument("spec")
    ap.add_argument("vcfg")
    ap.add_argument("task", type=int)
    ap.add_argument("route", choices=("s2", "cold", "mid", "coldcheck"))
    ap.add_argument("out")
    ap.add_argument("--start", default=None)
    args = ap.parse_args()

    fwd_head = subprocess.run(
        ["git", "-C", "/home/imalsky/VULCAN_Project/vulcan-forward", "log", "-1", "--format=%h"],
        capture_output=True,
        text=True,
        timeout=30,
    ).stdout.strip()
    fwd_dirty = (
        subprocess.run(
            ["git", "-C", "/home/imalsky/VULCAN_Project/vulcan-forward", "status", "-s"],
            capture_output=True,
            text=True,
            timeout=30,
        )
        .stdout.strip()
        .replace("\n", ";")
    )
    print(f"vulcan-forward {fwd_head} dirty: {fwd_dirty}", flush=True)

    from retrieval_framework.run_setup import export_runtime, load_spec

    spec = load_spec(args.spec)
    export_runtime(
        replace(spec.runtime, solver="fast", xla_flags=SINGLE_THREAD, gpu_memory_fraction=None, bt_buffers=None)
    )
    from retrieval_framework import pipeline as PL

    t0 = time.time()
    pipe = PL.build_pipeline(replace(spec.cfg, vulcan_cfg_name=args.vcfg))
    import jax
    import jax.numpy as jnp
    from vulcan3._convergence import _slope_min

    chem = pipe.fwd.chem
    m = chem.warm_start_ok.__self__
    elem = m.elem
    sidx = {k: int(v) for k, v in chem.sidx.items()}
    p_bar = np.asarray(chem.p_bar)
    print(f"build {time.time() - t0:.0f}s nz {chem.nz} count_max {chem.count_max}", flush=True)

    fb = np.load(glob.glob(f"scratch/co_fix/fb/{args.task:02d}_*.npz")[0])
    t = json.loads(str(fb["task"]))
    col = np.load(f"scratch/co_fix/cols/{t['col']}.npz")
    th_np = np.concatenate([[t["lnZ"], t["c_o"], float(col["lnKzz"]), t["s_o"]], col["tp"]])
    th = jnp.asarray(th_np)
    lnZ, c_o, s_o = t["lnZ"], t["c_o"], t["s_o"]

    if args.start is not None:
        y_warm = np.load(args.start)["y_final"]
    elif args.route == "s2":
        y_warm = col["y1"]
    elif args.route in ("cold", "coldcheck"):
        y_warm = fb["ycold"]
    else:
        y_warm = np.sqrt(fb["y2"] * fb["ycold"])

    def elem_err(y):
        z, c, s = elem.kinds
        target = elem.R0_ratios * np.exp(lnZ * z + c_o * c + s_o * s)
        a = (np.asarray(y, np.float64) @ elem.E_np).sum(axis=0)
        return a[1:] / a[0] / target - 1.0

    def run(th, y):
        if y is None:
            final, init = chem.run_diag(th)
        else:
            final, init = chem.run_diag(th, warm_y=y, lnZ_ref=0.0, c_o_ref=0.0, s_o_ref=0.0)
        cd = m.conv_diag(final)
        return {
            "y_final": final.y,
            "y_start": init.y,
            "t": final.t,
            "dt": final.dt,
            "longdy": final.longdy,
            "longdydt": final.longdydt,
            "accept": final.accept_count,
            "reason": final.termination_reason,
            "cert": cd.conv_normal,
            "branch": cd.conv_branch,
            "cell_species": cd.cell_species,
            "cell_layer": cd.cell_layer,
            "slope_min": _slope_min(final, m.cfg),
            "aflux_change": final.aflux_change,
            "budget_drift": final.budget_drift,
            "y_evo": final.y_evo,
            "t_evo": final.t_evo,
            "evo_idx": final.evo_idx,
        }

    t0 = time.time()
    if args.route == "coldcheck":
        r = jax.device_get(jax.jit(lambda th: run(th, None))(th))
    else:
        r = jax.device_get(jax.jit(run)(th, jnp.asarray(y_warm)))
    wall = time.time() - t0
    n = int(r["evo_idx"])
    r["y_evo"], r["t_evo"] = r["y_evo"][:n], r["t_evo"][:n]
    out = {k: np.asarray(v) for k, v in r.items()}
    out.update(
        y_warm=y_warm,
        theta=th_np,
        wall_s=wall,
        task=json.dumps(t),
        route=args.route,
        p_bar=p_bar,
        vcfg=args.vcfg,
        fwd=f"{fwd_head} {fwd_dirty}",
        species=json.dumps(sidx),
        elem_names=json.dumps(list(elem.names[1:])),
        elem_final=elem_err(r["y_final"]),
        elem_start=elem_err(r["y_start"]),
        elem_warm=elem_err(y_warm),
        elem_evo=np.array([elem_err(y) for y in out["y_evo"]]) if n else np.zeros((0, len(elem.names) - 1)),
    )
    np.savez(args.out, **out)

    deep = p_bar >= 1.0
    mix = lambda y: y / y.sum(1, keepdims=True)  # noqa: E731
    start_dev = np.max(np.abs(r["y_start"] / np.maximum(y_warm, 1e-300) - 1.0)[y_warm > 1.0])
    print(
        f"wall {wall:.0f}s accept {int(r['accept'])} t {float(r['t']):.3e} dt {float(r['dt']):.2e} longdy "
        f"{float(r['longdy']):.3g} longdydt {float(r['longdydt']):.3g} slope_min {float(r['slope_min']):.3g} cert "
        f"{bool(r['cert'])} branch {int(r['branch'])} reason {int(r['reason'])} "
        f"start max rel dev (y>1) {start_dev:.2e}",
        flush=True,
    )
    print(
        "elem warm",
        np.round(out["elem_warm"], 7),
        "start",
        np.round(out["elem_start"], 7),
        "final",
        np.round(out["elem_final"], 7),
        flush=True,
    )
    ref = fb["ycold"] if args.route == "coldcheck" else y_warm
    for sp in TRACK:
        i = sidx[sp]
        d = np.log10(mix(r["y_final"])[deep, i] / mix(ref)[deep, i])
        print(
            f"  {sp:4s} deep log10(final/{'saved cold' if args.route == 'coldcheck' else 'start'}) "
            f"max|.| {np.abs(d).max():.3f} mean {d.mean():+.3f}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
