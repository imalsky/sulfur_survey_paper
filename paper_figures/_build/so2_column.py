"""WASP-39b's converged VULCAN 3 column and the SO2 measure that the SO2 sensitivity scripts differentiate.

Import it before vulcan3: it sets the network, elements and solver, which vulcan3 reads once. A caller may name
another network in VULCAN3_NETWORK first. SO2 is the mean mixing ratio between 0.01 and 10 mbar.
"""
# ruff: noqa: T201 - a script: it reports by printing

import os
import time
from collections.abc import Callable
from pathlib import Path
from typing import NamedTuple

os.environ.setdefault("VULCAN3_NETWORK", "thermo/SNCHO_photo_network_2025.txt")
os.environ["VULCAN3_ATOM_LIST"] = "H,O,C,N,S"
os.environ["VULCAN3_SOLVER"] = "fast"  # reverse mode does not go through the ffi solver

import jax
import jax.numpy as jnp
import numpy as np
from vulcan3 import chem_funs, composition, op_jax, outer_loop
from vulcan3 import legacy_io as op
from vulcan3._convergence import certificate_failures
from vulcan3.config import load_config
from vulcan3.jax_step import make_atm_static
from vulcan3.state import RunState, legacy_view
from vulcan3.steady_state_grad import audit_adjoint_scope, make_body_terms, make_photo_recompute_k

YCONV = 1e-3  # both steady-state thresholds; the shipped ones are 1e-2 and 0.1
FINE_BINS_TO = 360.0  # nm, end of the 0.1 nm bins: past the lines of SH, which the 2 nm bins above them miss
P_TOP, P_BOTTOM = 1e-5, 1e-2  # bar, the layers whose SO2 is averaged
BAR = 1e6  # dyn cm^-2


class Column(NamedTuple):
    """What a sensitivity solve needs: its positional and keyword arguments, and the light and rates behind them.

    `point` is (loss, y, k_arr, atm, net) and `settings` the keyword arguments shared by both vulcan3 functions.
    `wave` [nbin] is in nm; `rates` maps the ln of a factor on the starlight [nbin] to the rate table [nr + 1, nz].
    """

    point: tuple
    settings: dict
    wave: np.ndarray
    rates: Callable[[jnp.ndarray], jnp.ndarray]


def converged_column(cache_dir: Path) -> Column:
    """Converge the column, check it with vulcan3's scope audit and return it.

    Parameters
    ----------
    cache_dir : Path
        Folder for JAX's compilation cache.

    Returns
    -------
    Column
        The arguments of the sensitivity functions.

    Raises
    ------
    RuntimeError
        If the column does not converge or the audit refuses it.
    """
    jax.config.update("jax_compilation_cache_dir", str(cache_dir))
    cfg = load_config("W39b")
    cfg.network = os.environ["VULCAN3_NETWORK"]
    cfg.use_print_prog = False
    cfg.yconv_cri = cfg.yconv_min = YCONV
    cfg.dbin_12trans = FINE_BINS_TO
    run = RunState.with_pre_loop_setup(cfg)
    _, atm_data, para = legacy_view(run)
    solver = op_jax.Ros2JAX()
    if run.photo_static is not None:
        solver._photo_static = run.photo_static
    integ = outer_loop.OuterLoop(solver, op.Output(cfg=cfg), cfg=cfg)
    solver.naming_solver(para)
    integ.prepare_runstate(run)
    atm_static = make_atm_static(atm_data, chem_funs.NETWORK.ni, atm_data.Tco.shape[0], cfg=cfg)
    start = time.time()
    final = jax.block_until_ready(integ._runner(integ.pack_state(run), atm_static))
    failures = certificate_failures(final, cfg, cfg.atom_list)
    print(f"column: {time.time() - start:.0f} s, {int(final.accept_count)} steps, longdy {float(final.longdy):.2e}")
    if failures:
        raise RuntimeError(f"the column did not converge: {failures}")

    atm, body_terms = make_body_terms(integ, final, atm_static)
    photo = integ.photo_static
    wave = np.asarray(photo.bins)

    def rates(ln_flux: jnp.ndarray) -> jnp.ndarray:
        factor = jnp.exp(ln_flux)  # on the direct and the scattered starlight
        scaled = photo._replace(sflux_top=photo.sflux_top * factor)
        return make_photo_recompute_k(scaled, final._replace(dflux_u=final.dflux_u * factor))(final.y)

    # The run refreshes photolysis every few steps, so its last table lags the state (by 1e-5 at most in any rate).
    # The gradient is taken at the table that belongs to the final state.
    k_arr = rates(jnp.zeros(wave.size))
    so2 = chem_funs.NETWORK.species_idx["SO2"]
    pressure = np.asarray(atm_data.pco) / BAR
    layers = np.flatnonzero((pressure > P_TOP) & (pressure < P_BOTTOM))

    def ln_so2(y: jnp.ndarray) -> jnp.ndarray:
        return jnp.log(jnp.mean((y[:, so2] / y.sum(axis=1))[layers]))

    # The steady state of the hydrostatically balanced step depends a little on the step length (SO2 by up to 4% near
    # 0.01 mbar between 2e6 and 1e7 s), so the gradient takes the step the column converged with. With vulcan3's
    # default of 1e7 s the audit refuses the column.
    body_dt = float(final.dt)
    feedback = make_photo_recompute_k(photo, final)
    print(f"mean SO2 {float(jnp.exp(ln_so2(final.y))):.6e} over {layers.size} layers, step length {body_dt:.3e} s")
    point = (ln_so2, final.y, k_arr, atm, chem_funs.NET_JAX)
    audit = audit_adjoint_scope(
        *point[1:],
        cfg=cfg,
        final_state=final,
        loss_fn=ln_so2,
        photo_recompute_k=feedback,
        body_terms=body_terms,
        body_dt=body_dt,
    )
    print(f"audit: largest change of a cell in one step {audit['max_rel_defect']:.2e}, findings {audit['findings']}")
    if not audit["ok"]:
        raise RuntimeError("the scope audit refuses this state: see the findings above")
    settings = {
        "compo_array": jnp.asarray(composition.compo_array)[: chem_funs.NETWORK.ni],
        "dz": final.dz,
        "body_dt": body_dt,
        "photo_recompute_k": feedback,
        "body_terms": body_terms,
        "return_info": True,
    }
    return Column(point, settings, wave, rates)


def report_solve(start: float, info: dict) -> None:
    """Print the time since `start` and the scalar diagnostics vulcan3 returned."""
    scalars = {name: value for name, value in info.items() if np.isscalar(value)}
    print(f"gradient: {time.time() - start:.0f} s, {scalars}, residuals {info['resids']}")
