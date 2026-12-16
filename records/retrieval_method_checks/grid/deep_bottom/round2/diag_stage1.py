"""Re-run stage 1 of one column and save its exit state, to locate the negative densities stage 2 refused.

Usage (from the vulcan-retrieval root): python scratch/deep_bottom/round2/diag_stage1.py PLANET BOTTOM TINT:LNKZZ
Writes round2/res/diag_<planet>_<bottom>_<case>.npz.
"""

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import run_case2 as RC  # noqa: E402


def main():
    """Run stage 1 of one column, print where it ended and which cells are negative, and save its exit state."""
    planet, bottom, case = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    from retrieval_framework import config_schema as C
    from retrieval_framework.run_setup import export_runtime, load_spec

    spec_name, deep = RC.PLANETS[planet]
    spec = load_spec(f"runs/survey/{spec_name}.yaml")
    export_runtime(
        replace(spec.runtime, solver="fast", xla_flags=RC.SINGLE_THREAD, gpu_memory_fraction=None, bt_buffers=None)
    )
    vcfg = spec.cfg.vulcan_cfg_name if bottom == 10 else str(deep[bottom])
    cfg = replace(spec.cfg, vulcan_cfg_name=vcfg, nu_min=RC.NU_MIN)
    C.export_network(cfg)
    import jax.numpy as jnp
    from retrieval_framework import retrieval_forward as RF

    fwd = RF.build_retrieval_forward(cfg)
    chem = fwd.chem
    p = np.asarray(chem.p_bar)
    tint, lnkzz = (float(v) for v in case.split(":"))
    tp = np.array([RC.TIRR_FRAC * cfg.prior_Tirr[0] / 0.4, RC.LOG10KAPPA, RC.LOG10GAMMA, tint])
    T = np.asarray(fwd.tp_model.eval(jnp.asarray(tp), jnp.asarray(p)))
    th = jnp.asarray(np.concatenate([[0.0, 0.0, lnkzz, 0.0], tp]))
    y1, cd1 = chem.converged_y(th, return_conv_diag=True, allow_uncertified=True)
    y1 = np.asarray(y1)
    sp = np.array(sorted(chem.sidx, key=chem.sidx.get))
    neg = np.argwhere(y1 < 0)
    print(
        f"stage1 cert {bool(np.asarray(cd1.conv_normal) > 0.5)} acc {int(cd1.accept_count)} term "
        f"{int(cd1.termination_reason)} longdy {float(cd1.longdy):.3g} cell layer {int(cd1.cell_layer)} "
        f"(p {p[int(cd1.cell_layer)]:.3g} bar, T {T[int(cd1.cell_layer)]:.0f} K) species {sp[int(cd1.cell_species)]} "
        f"t {float(cd1.t):.3g} s dt {float(cd1.dt):.3g} s; finite {bool(np.all(np.isfinite(y1)))}; "
        f"{len(neg)} negative cells",
        flush=True,
    )
    n_tot = y1[:, np.asarray(fwd.gas_mask) > 0].sum(axis=1)
    for z, i in neg[np.argsort(y1[neg[:, 0], neg[:, 1]])][:15]:
        print(
            f"  layer {z} p {p[z]:.3g} bar T {T[z]:.0f} K {sp[i]} y {y1[z, i]:.3g} cm^-3 (X {y1[z, i] / n_tot[z]:.2e})"
        )
    np.savez(
        R := RC.R2 / "res" / f"diag_{planet}_{bottom}_{case.replace(':', '_')}.npz",
        p_bar=p,
        T=T,
        y1=y1,
        species=sp,
        accept=int(cd1.accept_count),
        term=int(cd1.termination_reason),
        longdy=float(cd1.longdy),
        cell_layer=int(cd1.cell_layer),
        cell_species=int(cd1.cell_species),
    )
    print(f"wrote {R}")


if __name__ == "__main__":
    main()
