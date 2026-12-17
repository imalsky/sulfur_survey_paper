"""RT-only steps at a saved converged column: the RT parameters and the mass in the RT alone, chemistry frozen.

Run from the work directory of fd_solve.py. Usage:
  fd_rt.py --config CONFIG_JSON --jobs JOBS_JSON --ref ID --out OUT_DIR

Reads OUT_DIR/job_<ID>.npz (its column Y and theta), evaluates JOBS_JSON["rt_steps"] ({"param": name or "lnM_rt",
"delta"}) and writes OUT_DIR/rt_<ID>.npz. The RT is jitted with the k-tables as an argument (the engine's rt.jit), as
the pipeline's own RT is.
"""

import argparse
import json
import time
from dataclasses import replace
from pathlib import Path

import numpy as np


def main():
    """Evaluate the RT-only steps and save them."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--ref", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    spec = json.loads(Path(a.jobs).read_text())
    out = Path(a.out)
    saved = np.load(out / f"job_{a.ref:03d}.npz")
    if float(saved["dlnM_all"]) != 0.0:
        raise SystemExit("the reference column must be at the fixed mass")

    from retrieval_framework import config_schema as C, hardware
    from retrieval_framework.nautilus_report import config_from_json

    cfg = replace(config_from_json(Path(a.config)), out_dir=out.resolve())
    C.export_network(cfg)
    print("solver:", hardware.choose_solver(), flush=True)
    import jax.numpy as jnp

    from retrieval_framework import pipeline as P

    t0 = time.perf_counter()
    pipe = P.build_pipeline(cfg)
    print(f"built in {time.perf_counter() - t0:.0f} s", flush=True)
    names = list(pipe.names)
    if names != list(spec["names"]):
        raise SystemExit(f"pipeline parameters {names} differ from the jobs' {spec['names']}")
    fwd = pipe.fwd

    def mu_fn(y, th, dm):
        aux = fwd.aux_from_y(y, th[: pipe.n_chem_tp])
        lnR0, cloud, lnM = pipe.rt_args(th)
        return pipe._mu_from_depth(fwd.rt_depth(aux, lnR0, cloud, lnM + dm), th)

    rt_mu = fwd.rt.jit(mu_fn)
    Y = jnp.asarray(saved["Y"])
    th0 = np.asarray(saved["theta"], np.float64)

    def ev(th, dm):
        return np.asarray(rt_mu(Y, jnp.asarray(th, pipe.dtype), jnp.asarray(dm, pipe.dtype)), np.float64)

    t1 = time.perf_counter()
    m0 = ev(th0, 0.0)
    print(
        f"first RT (with compile) {time.perf_counter() - t1:.0f} s; against the solve's depth max |d| "
        f"{np.abs(m0 - saved['mu']).max() * 1e6:.4f} ppm",
        flush=True,
    )
    steps, mus = [], []
    t2 = time.perf_counter()
    for s in spec["rt_steps"]:
        th = th0.copy()
        dm = 0.0
        if s["param"] == "lnM_rt":
            dm = float(s["delta"])
        else:
            th[names.index(s["param"])] += float(s["delta"])
        mus.append(ev(th, dm))
        steps.append((s["param"], float(s["delta"])))
    print(f"{len(steps)} RT-only evaluations in {time.perf_counter() - t2:.0f} s", flush=True)
    np.savez(
        out / f"rt_{a.ref:03d}.npz",
        params=np.array([p for p, _ in steps]),
        deltas=np.array([d for _, d in steps]),
        mu=np.array(mus),
        mu0=m0,
        theta0=th0,
    )
    (out / f"done_rt_{a.ref:03d}.marker").write_text("done\n")


if __name__ == "__main__":
    main()
