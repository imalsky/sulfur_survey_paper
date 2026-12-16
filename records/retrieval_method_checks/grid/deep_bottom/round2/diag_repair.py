"""Locate why stage 2 refused the saved stage-1 column: element sums against the cold start, and the repair factors.

Usage (from the vulcan-retrieval root): python scratch/deep_bottom/round2/diag_repair.py PLANET BOTTOM TINT:LNKZZ
Reads round2/res/diag_<planet>_<bottom>_<case>.npz (diag_stage1.py); no solve.
"""

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import run_case2 as RC  # noqa: E402

KB = 1.380649e-16  # erg/K


def main():
    """Print the element sums and repair factors of one saved stage-1 column against its cold start."""
    planet, bottom, case = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    from retrieval_framework import config_schema as C
    from retrieval_framework.run_setup import export_runtime, load_spec

    spec_name, deep = RC.PLANETS[planet]
    spec = load_spec(f"runs/survey/{spec_name}.yaml")
    export_runtime(
        replace(spec.runtime, solver="fast", xla_flags=RC.SINGLE_THREAD, gpu_memory_fraction=None, bt_buffers=None)
    )
    cfg = replace(spec.cfg, vulcan_cfg_name=str(deep[bottom]), nu_min=RC.NU_MIN)
    C.export_network(cfg)
    import jax.numpy as jnp
    from retrieval_framework import retrieval_forward as RF

    fwd = RF.build_retrieval_forward(cfg)
    chem = fwd.chem
    setup = chem.prep_pv.__self__
    d = np.load(RC.R2 / "res" / f"diag_{planet}_{bottom}_{case.replace(':', '_')}.npz")
    y1, T, p = d["y1"], d["T"], d["p_bar"]
    tint, lnkzz = (float(v) for v in case.split(":"))
    tp = np.array([RC.TIRR_FRAC * cfg.prior_Tirr[0] / 0.4, RC.LOG10KAPPA, RC.LOG10GAMMA, tint])
    th = jnp.asarray(np.concatenate([[0.0, 0.0, lnkzz, 0.0], tp]))
    pv = chem.prep_pv(th)  # the cold start at this theta
    compo = np.asarray(setup.compo_run, dtype=np.float64)
    a_cold = np.asarray(pv.atom_ini, dtype=np.float64)
    a_y1 = (y1 @ compo).sum(axis=0)
    print(
        "layer-summed atoms, stage-1 exit / cold start - 1, by runner atom:",
        np.array2string(a_y1 / a_cold - 1, precision=3),
    )
    M = np.asarray(pv.n_0, dtype=np.float64)
    print(f"layer totals: max |sum(y1)/M - 1| {np.max(np.abs(y1.sum(axis=1) / M - 1)):.3e}")
    guess = setup.elem.guess(0.0, 0.0, 0.0, jnp.asarray(y1), 0.0, 0.0, 0.0)
    y0, min_adj = setup.elem.project(guess, jnp.asarray(M), 0.0, 0.0, 0.0)
    y0 = np.asarray(y0)
    print(
        f"repair of the stage-1 exit: min factor {float(min_adj):.4g}; negative cells after repair "
        f"{int(np.sum(y0 < 0))}, min {y0.min():.3g} cm^-3"
    )
    sp = d["species"]
    E = np.asarray(setup.elem.E_np)
    A1 = (y1 @ E).sum(axis=0)
    A0 = (np.asarray(pv.y_ini) @ E).sum(axis=0)
    print(
        "element ratios to H, stage-1 exit against cold start:",
        dict(zip(setup.elem.names, np.round((A1[1:] / A1[0]) / (A0[1:] / A0[0]), 4).tolist(), strict=False)),
    )
    for z, i in np.argwhere(y0 < 0)[:10]:
        print(
            f"  layer {z} p {p[z]:.3g} bar T {T[z]:.0f} K {sp[i]} repaired y {y0[z, i]:.3g}, stage-1 y {y1[z, i]:.3g}"
        )


if __name__ == "__main__":
    main()
