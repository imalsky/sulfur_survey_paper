"""Cold-solve chosen parameter points of a run's forward model and save the binned model depth of each.

Run from a work directory that holds the run's case files at the config's relative paths (data/survey/<case>/).

Usage:
  fd_solve.py --config CONFIG_JSON --obs OBS_NPZ --jobs JOBS_JSON --ids 0,1,2 --out OUT_DIR


Each job of JOBS_JSON is {"id", "label", "theta" [n_dim], "dlnM_all"}. dlnM_all != 0 moves the planet mass
everywhere it enters: the chemistry's Mp (a copy of the case's vulcan3 config with Mp e^dlnM_all) and the T-P and RT
gravity (tp_gravity_cgs e^dlnM_all, which is also the RT's g at rp_cm). All jobs of one call share one dlnM_all
(one pipeline per process).

The RT-only steps are fd_rt.py's (it jits the RT with the k-tables as an argument; jitting them as constants here
compiled for over 20 minutes and was abandoned).
"""

import argparse
import json
import time
from dataclasses import replace
from pathlib import Path

import numpy as np


def main():
    """Cold-solve the requested jobs and save them."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--obs", required=True)
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--ids", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    spec = json.loads(Path(a.jobs).read_text())
    jobs = {j["id"]: j for j in spec["jobs"]}
    ids = [int(s) for s in a.ids.split(",")]
    dl = {float(jobs[i]["dlnM_all"]) for i in ids}
    if len(dl) != 1:
        raise SystemExit(f"jobs {ids} mix dlnM_all values {dl}: one pipeline per process")
    dlnM_all = dl.pop()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    from retrieval_framework import config_schema as C, hardware, provenance
    from retrieval_framework.nautilus_report import config_from_json

    cfg = config_from_json(Path(a.config))
    cfg = replace(cfg, out_dir=out.resolve())
    if dlnM_all != 0.0:
        _, case = provenance.case_config(cfg.vulcan_cfg_name)
        mp = float(case["Mp"]) * float(np.exp(dlnM_all))
        vpath = out / f"vulcan_cfg_dlnM{dlnM_all:+.5f}.yaml"
        provenance.write_case_variant(cfg.vulcan_cfg_name, vpath, Mp=mp)
        cfg = replace(
            cfg, vulcan_cfg_name=str(vpath), tp_gravity_cgs=float(cfg.tp_gravity_cgs) * float(np.exp(dlnM_all))
        )
        print(
            f"mass everywhere: dlnM {dlnM_all:+.5f}, Mp {mp:.6e} g, tp_gravity_cgs {cfg.tp_gravity_cgs:.4f}", flush=True
        )
    C.export_network(cfg)
    print("solver:", hardware.choose_solver(), flush=True)
    import jax
    import jax.numpy as jnp

    from retrieval_framework import pipeline as P

    t0 = time.perf_counter()
    pipe = P.build_pipeline(cfg)
    with np.load(a.obs) as z:
        depth, sigma = np.asarray(z["depth"]), np.asarray(z["sigma"])
        for k in ("wl", "wl_lo", "wl_hi", "group"):
            if not np.array_equal(z[k], pipe.obs[k]):
                raise SystemExit(f"observations {k} differ from the rebuilt pipeline's")
    print(
        f"built in {time.perf_counter() - t0:.0f} s; device {jax.devices()[0]}; params {list(pipe.names)}", flush=True
    )
    if list(pipe.names) != list(spec["names"]):
        raise SystemExit(f"pipeline parameters {pipe.names} differ from the jobs' {spec['names']}")
    dj, sj = jnp.asarray(depth), jnp.asarray(sigma)

    def logl(mu):
        return float(pipe.nuisance.log_marginal(pipe.nuisance.stats(jnp.asarray(mu), dj, sj), sj))

    cols = {}
    for i in ids:
        j = jobs[i]
        th = jnp.asarray(np.asarray(j["theta"], np.float64)[None], pipe.dtype)
        t1 = time.perf_counter()
        Y, cd = pipe._solve_cold_batch(th[:, : pipe.n_chem_tp])
        jax.block_until_ready(Y)
        ts = time.perf_counter() - t1
        mu = np.asarray(pipe.observed_depth_from_y_jit(Y, th), np.float64)[0]
        tp_ok = bool(pipe.tp_valid(th[0]))
        conv = bool(np.asarray(cd.conv_normal)[0] > 0.5)
        ok = conv and tp_ok and bool(np.all(np.isfinite(mu)))
        L = logl(mu) if np.all(np.isfinite(mu)) else float("nan")
        print(
            f"job {i:3d} {j['label']:28s} ok {ok} conv {conv} tp {tp_ok} acc {int(cd.accept_count[0]):6d} "
            f"term {int(cd.termination_reason[0])} longdy {float(cd.longdy[0]):.3g} logL {L:10.4f} solve {ts:6.0f} s",
            flush=True,
        )
        np.savez(
            out / f"job_{i:03d}.npz",
            id=i,
            label=j["label"],
            theta=np.asarray(j["theta"]),
            dlnM_all=dlnM_all,
            mu=mu,
            ok=ok,
            conv=conv,
            tp_ok=tp_ok,
            logL=L,
            acc=int(cd.accept_count[0]),
            term=int(cd.termination_reason[0]),
            longdy=float(cd.longdy[0]),
            t_solve=ts,
            tp_gravity_cgs=float(cfg.tp_gravity_cgs),
            Y=np.asarray(Y)[0],
        )
        cols[i] = Y

    (out / f"done_{ids[0]:03d}.marker").write_text("done\n")


if __name__ == "__main__":
    main()
