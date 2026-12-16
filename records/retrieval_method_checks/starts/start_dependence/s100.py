"""Two-stage against cold on the current 100 bar survey model, for prior draws of one survey spec.

python scratch/start_dependence/s100.py chem SPEC IDX ROUTE     ROUTE: s1s2 (production two-stage) or cold
python scratch/start_dependence/s100.py rt   SPEC IDX           spectra and log L of both columns (lnR0 fitted on s1s2)
python scratch/start_dependence/s100.py cont SPEC IDX ROUTE VCFG  continue the ROUTE column with zero increments
Draw IDX of the spec's own prior (seeded per planet, T-P window redraws as the sampler does), clouds at the bottom of
their prior (clear sky) and nuisances mid-prior. Outputs in scratch/start_dependence/s100/.
"""

import json
import os
import sys
import time
import zlib
from dataclasses import replace

import numpy as np

SINGLE_THREAD = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
OUT = "scratch/start_dependence/s100"
N_DRAWS = 8
LNR0_GRID = 5


def build(spec_path, vcfg=None):
    """Build the single-thread pipeline of the spec, optionally with another vulcan3 config, and load the data."""
    from retrieval_framework.run_setup import export_runtime, load_spec

    spec = load_spec(spec_path)
    export_runtime(
        replace(spec.runtime, solver="fast", xla_flags=SINGLE_THREAD, gpu_memory_fraction=None, bt_buffers=None)
    )
    from retrieval_framework import pipeline as PL

    cfg = spec.cfg if vcfg is None else replace(spec.cfg, vulcan_cfg_name=vcfg)
    pipe = PL.build_pipeline(cfg)
    PL.load_real_into_pipe(pipe)
    return pipe


def draw(pipe, spec_path, idx):
    """Return the spec's name and the theta of prior draw idx, with clouds at the bottom of their priors."""
    import jax
    import jax.numpy as jnp

    name = os.path.basename(spec_path).removesuffix(".yaml")
    key = jax.random.PRNGKey(zlib.crc32(name.encode()) % (2**31))
    u = np.array(pipe.sample_prior_u(key, N_DRAWS)[idx], np.float64)
    u[pipe._cloud_lo : pipe._cloud_lo + pipe.n_cloud] = -50.0  # sigmoid -> bottom of the cloud priors
    nct = pipe.n_chem_tp
    u_mid = np.zeros_like(u)
    u_mid[:nct] = u[:nct]
    u_mid[pipe._cloud_lo : pipe._cloud_lo + pipe.n_cloud] = -50.0
    theta = np.array(pipe.theta_from_u(jnp.asarray(u_mid)), np.float64)
    return name, theta


def tag(name, idx, route):
    """Return the output file name of one draw and route."""
    return f"{OUT}/{name}_{idx}_{route}.npz"


def diag(m, final):
    """Return the convergence diagnostics of a final solver state as a dict."""
    cd = m.conv_diag(final)
    return {
        "cert": cd.conv_normal,
        "accept": final.accept_count,
        "t": final.t,
        "dt": final.dt,
        "longdy": final.longdy,
        "longdydt": final.longdydt,
        "reason": final.termination_reason,
        "branch": cd.conv_branch,
    }


def do_chem(spec_path, idx, route):
    """Solve the chemistry of draw idx by the two-stage or cold route and save the column."""
    pipe = build(spec_path)
    import jax
    import jax.numpy as jnp

    name, theta = draw(pipe, spec_path, idx)
    chem, nct = pipe.fwd.chem, pipe.n_chem_tp
    m = chem.warm_start_ok.__self__
    th = jnp.asarray(theta[:nct])
    run_cold = jax.jit(lambda th: (lambda f: (f[0].y, diag(m, f[0])))(chem.run_diag(th)))
    res = {
        "theta": theta,
        "names": json.dumps(list(pipe.names)),
        "p_bar": np.asarray(chem.p_bar),
        "species": json.dumps({k: int(v) for k, v in chem.sidx.items()}),
        "T": np.asarray(m.tp_eval(th[pipe.n_chem :], jnp.asarray(chem.p_bar))),
    }
    t0 = time.time()
    if route == "s1s2":
        th1 = pipe.fwd._baseline_composition(th, 0)
        y1, d1 = jax.device_get(run_cold(th1))
        res.update(y1=y1, **{f"s1_{k}": np.asarray(v) for k, v in d1.items()}, s1_wall=time.time() - t0)
        res["start_ok"] = bool(chem.warm_start_ok(th, jnp.asarray(y1), 0.0, 0.0, 0.0))
        run_warm = jax.jit(
            lambda th, y: (lambda f: (f[0].y, diag(m, f[0])))(
                chem.run_diag(th, warm_y=y, lnZ_ref=0.0, c_o_ref=0.0, s_o_ref=0.0)
            )
        )
        y, d = jax.device_get(run_warm(th, jnp.asarray(y1)))
    else:
        y, d = jax.device_get(run_cold(th))
    res.update(y=y, **{k: np.asarray(v) for k, v in d.items()}, wall=time.time() - t0)
    np.savez(tag(name, idx, route), **res)
    print(
        name,
        idx,
        route,
        {k: float(v) for k, v in d.items()},
        f"{time.time() - t0:.0f}s",
        f"theta[:{nct}]",
        np.round(theta[:nct], 3),
        flush=True,
    )


def do_rt(spec_path, idx):
    """Compute the spectra and log L of the two saved columns of draw idx, with lnR0 fitted on the two-stage one."""
    pipe = build(spec_path)
    import jax.numpy as jnp

    name, theta = draw(pipe, spec_path, idx)
    fwd, nct = pipe.fwd, pipe.n_chem_tp
    a, b = np.load(tag(name, idx, "s1s2")), np.load(tag(name, idx, "cold"))
    ya, yb = jnp.asarray(a["y"]), jnp.asarray(b["y"])

    def th_at(lnR0):
        t = theta.copy()
        t[pipe.lnR0_idx] = lnR0
        return jnp.asarray(t)

    def logl(y, lnR0):
        t = th_at(lnR0)
        return float(pipe._rt_val((fwd.aux_from_y(y, t[:nct]), t))[0])

    lo, hi = float(pipe.param_prior_lo[pipe.lnR0_idx]), float(pipe.param_prior_hi[pipe.lnR0_idx])
    grid = np.linspace(lo, hi, LNR0_GRID)
    ll = np.array([logl(ya, g) for g in grid])
    j = int(np.clip(np.nanargmax(ll), 1, LNR0_GRID - 2))
    c2, c1, _ = np.polyfit(grid[j - 1 : j + 2], ll[j - 1 : j + 2], 2)
    best = float(np.clip(-c1 / (2 * c2), lo, hi)) if c2 < 0 else float(grid[np.nanargmax(ll)])
    la, lb = logl(ya, best), logl(yb, best)
    t = th_at(best)
    da = np.asarray(fwd.rt_depth(fwd.aux_from_y(ya, t[:nct]), *pipe.rt_args(t)), np.float64)
    db = np.asarray(fwd.rt_depth(fwd.aux_from_y(yb, t[:nct]), *pipe.rt_args(t)), np.float64)
    np.savez(
        f"{OUT}/{name}_{idx}_rt.npz",
        lnR0=best,
        logl_s1s2=la,
        logl_cold=lb,
        depth_s1s2=da,
        depth_cold=db,
        wl_um=np.asarray(fwd.wl_um, np.float64),
        grid=grid,
        ll_grid=ll,
    )
    print(name, idx, f"lnR0 {best:+.4f} lnL s1s2 {la:.2f} cold {lb:.2f} d {lb - la:+.3f}", flush=True)


def do_cont(spec_path, idx, route, vcfg):
    """Continue the saved column of draw idx and route with zero composition increments, and save it."""
    pipe = build(spec_path, vcfg)
    import jax
    import jax.numpy as jnp

    name, theta = draw(pipe, spec_path, idx)
    chem, nct = pipe.fwd.chem, pipe.n_chem_tp
    m = chem.warm_start_ok.__self__
    th = jnp.asarray(theta[:nct])
    y0 = jnp.asarray(np.load(tag(name, idx, route))["y"])
    run = jax.jit(
        lambda th, y: (lambda f: (f[0].y, diag(m, f[0]), f[0].y_evo, f[0].t_evo, f[0].evo_idx, f[1].y))(
            chem.run_diag(th, warm_y=y, lnZ_ref=th[0], c_o_ref=th[1], s_o_ref=th[3])
        )
    )
    t0 = time.time()
    y, d, ye, te, n, ys = jax.device_get(run(th, y0))
    n = int(n)
    np.savez(
        tag(name, idx, f"{route}_cont"),
        y=y,
        y_warm=np.asarray(y0),
        y_start=ys,
        y_evo=ye[:n],
        t_evo=te[:n],
        **{k: np.asarray(v) for k, v in d.items()},
        wall=time.time() - t0,
    )
    print(name, idx, route, "cont", {k: float(v) for k, v in d.items()}, f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "chem":
        do_chem(sys.argv[2], int(sys.argv[3]), sys.argv[4])
    elif mode == "rt":
        do_rt(sys.argv[2], int(sys.argv[3]))
    else:
        do_cont(sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5])
