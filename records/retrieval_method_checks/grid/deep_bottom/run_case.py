"""Solve one survey planet's forward cases with the 10-bar or the 100-bar chemistry bottom and save the columns.

Usage (from the vulcan-retrieval root):
    python scratch/deep_bottom/run_case.py PLANET {10,100} [--only LABEL ...] [--cases TINT:LNKZZ ...]
The production two-stage cold solve (stage 1 at baseline composition, stage 2 warm from it), the clear-sky
transmission spectrum on the case's own RT grid (art_pbtm_bar 10 bar in both), nu_min 826 cm^-1 for every planet.
One npz per case in scratch/deep_bottom/res/; a case whose file exists is skipped.
"""

import argparse
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

HERE = Path("scratch/deep_bottom")
SINGLE_THREAD = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
PLANETS = {
    "w107b": ("wasp107b_all", "W107b_survey_cap10k"),
    "toi1130b": ("toi1130b_all", "TOI1130b_cap10k"),
    "hatp12b": ("hatp12b_all", "HATP12b_cap10k"),
}
NU_MIN = 826.0  # cm^-1 (12.1 um): the MIRI cases' band edge, for a 1-12 um comparison on every planet
TIRR_FRAC = 0.7  # Tirr = 0.7 sqrt(2) Teq; the specs' prior is [0.4, 1.4] sqrt(2) Teq
LOG10KAPPA, LOG10GAMMA = -2.0, -0.5
LNZ_HIGH = 2.3


def main():
    """Solve the cases of one planet with the 10-bar or 100-bar bottom and save one npz per case and lnZ."""
    ap = argparse.ArgumentParser()
    ap.add_argument("planet", choices=sorted(PLANETS))
    ap.add_argument("bottom", choices=["10", "100"])
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--cases", nargs="*", default=None, help="Tint (K) and lnKzz pairs, e.g. 550:9.21 300:6.91")
    args = ap.parse_args()

    from retrieval_framework import config_schema as C
    from retrieval_framework.run_setup import export_runtime, load_spec

    spec_name, case_cfg = PLANETS[args.planet]
    spec = load_spec(f"runs/survey/{spec_name}.yaml")
    export_runtime(
        replace(spec.runtime, solver="fast", xla_flags=SINGLE_THREAD, gpu_memory_fraction=None, bt_buffers=None)
    )
    vcfg = spec.cfg.vulcan_cfg_name if args.bottom == "10" else str(HERE / "configs" / f"{case_cfg}_100bar.yaml")
    cfg = replace(spec.cfg, vulcan_cfg_name=vcfg, nu_min=NU_MIN)
    C.export_network(cfg)
    import jax.numpy as jnp
    from retrieval_framework import retrieval_forward as RF

    t0 = time.time()
    fwd = RF.build_retrieval_forward(cfg)
    chem = fwd.chem
    p = np.asarray(chem.p_bar)
    print(
        f"build {time.time() - t0:.1f}s; nz {chem.nz}; p {p[0]:.4g}..{p[-1]:.4g} bar; "
        f"RT {fwd.p_art_bar.max():.3g}..{fwd.p_art_bar.min():.3g} bar, {fwd.wl_um.size} bands "
        f"{fwd.wl_um.min():.3f}-{fwd.wl_um.max():.3f} um",
        flush=True,
    )

    tirr = TIRR_FRAC * cfg.prior_Tirr[0] / 0.4
    kz_top = float(cfg.prior_lnKzz[1])
    tint_lo, tint_hi = (float(v) for v in cfg.prior_Tint)
    # Cold interior and high Kzz first: the quench sits deepest there, so a trim loses the least.
    cases = []
    for tint in (tint_lo, 300.0):
        for lnkzz in (kz_top, 0.0):
            cases.append((f"Tint{tint:.0f}_lnK{lnkzz:+.2f}", tint, lnkzz))
    if args.cases:
        pairs = [tuple(float(v) for v in c.split(":")) for c in args.cases]
        cases = [(f"Tint{t:.0f}_lnK{k:+.2f}", t, k) for t, k in pairs]
    p_chk = np.logspace(-8.0, 2.0, 401)  # the 100-bar grid's span: what a deep retrieval would test
    for label, tint, lnkzz in cases:
        if args.only and label not in args.only:
            continue
        tp = np.array([tirr, LOG10KAPPA, LOG10GAMMA, tint])
        T = np.asarray(fwd.tp_model.eval(jnp.asarray(tp), jnp.asarray(p)))
        T_chk = np.asarray(fwd.tp_model.eval(jnp.asarray(tp), jnp.asarray(p_chk)))
        in_window_100 = bool(np.all((T_chk >= fwd.tp_model.T_min) & (T_chk <= fwd.tp_model.T_max)))
        in_window_10 = bool(np.all(((T_chk >= fwd.tp_model.T_min) & (T_chk <= fwd.tp_model.T_max))[p_chk <= 10.0]))
        todo = [
            lz
            for lz in (0.0, LNZ_HIGH)
            if not (HERE / "res" / f"{args.planet}_{args.bottom}_{label}_lnZ{lz:+.1f}.npz").exists()
        ]
        if not todo:
            continue
        th0 = jnp.asarray(np.concatenate([[0.0, 0.0, lnkzz, 0.0], tp]))
        t1 = time.time()
        y1, cd1 = chem.converged_y(th0, return_conv_diag=True, allow_uncertified=True)
        s1 = time.time() - t1
        print(
            f"{label} stage1 {s1:.0f}s cert {bool(np.asarray(cd1.conv_normal) > 0.5)} acc {int(cd1.accept_count)} "
            f"term {int(cd1.termination_reason)}; T {T.min():.0f}-{T.max():.0f} K, window 10/100 bar "
            f"{in_window_10}/{in_window_100}",
            flush=True,
        )
        for lz in todo:
            th = th0.at[0].set(lz)
            t2 = time.time()
            y2, cd2 = chem.converged_y(th, warm_y=y1, lnZ_ref=0.0, c_o_ref=0.0, s_o_ref=0.0, return_conv_diag=True)
            s2 = time.time() - t2
            y2 = np.asarray(y2)
            y_eq = np.asarray(chem.prep_pv(th).y_ini)
            fin = bool(np.all(np.isfinite(y2)))
            depth = np.full(fwd.wl_um.size, np.nan)
            if fin:
                aux = fwd.aux_from_y(jnp.asarray(y2), th)
                depth = np.asarray(fwd.rt_depth(aux, 0.0, None))
            cert = bool(np.asarray(cd2.conv_normal) > 0.5)
            np.savez(
                HERE / "res" / f"{args.planet}_{args.bottom}_{label}_lnZ{lz:+.1f}.npz",
                p_bar=p,
                T=T,
                y=y2,
                y_eq=y_eq,
                y_stage1=np.asarray(y1),
                theta=np.asarray(th),
                species=np.array(sorted(chem.sidx, key=chem.sidx.get)),
                gas_mask=np.asarray(fwd.gas_mask),
                wl_um=fwd.wl_um,
                nu_edges=fwd.nu_edges,
                depth=depth,
                certified=cert,
                accept_count=int(cd2.accept_count),
                termination_reason=int(cd2.termination_reason),
                longdy=float(np.asarray(cd2.longdy)),
                stage1_certified=bool(np.asarray(cd1.conv_normal) > 0.5),
                stage1_s=s1,
                stage2_s=s2,
                in_window_10=in_window_10,
                in_window_100=in_window_100,
                vulcan_cfg=vcfg,
            )
            print(
                f"{label} lnZ {lz:+.1f} stage2 {s2:.0f}s cert {cert} acc {int(cd2.accept_count)} "
                f"term {int(cd2.termination_reason)} longdy {float(np.asarray(cd2.longdy)):.3g} finite {fin}",
                flush=True,
            )
    return 0


if __name__ == "__main__":
    sys.exit(main())
