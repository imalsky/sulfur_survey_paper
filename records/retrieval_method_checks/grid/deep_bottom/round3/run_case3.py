"""Solve one survey planet's forward column at the cold corner of the T-P prior, at a 100 or 1000 bar bottom.

Usage (from the vulcan-retrieval root):
    python scratch/deep_bottom/round3/run_case3.py PLANET {100,1000} --lnkzz K --lnz Z
Round 2's run_case2.py with the T-P corner: Tint 300 K, log10 kappa -4, log10 gamma log10(2), Tirr at its prior floor
(0.4 sqrt(2) Teq). If the corner leaves the T window on the ART grid, log10 kappa steps up by KAPPA_STEP until the
window keeps it, and the value used is saved. One npz per column in round3/res/; an existing file is skipped.
"""

import argparse
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

R1 = Path("scratch/deep_bottom")
R2 = R1 / "round2"
R3 = R1 / "round3"
SINGLE_THREAD = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
# planet -> (spec, {bottom: vulcan3 config}); 10 bar is the spec's own config
PLANETS = {
    "hatp12b": (
        "hatp12b_all",
        {100: R1 / "configs/HATP12b_cap10k_100bar.yaml", 1000: R2 / "configs/HATP12b_cap10k_1000bar.yaml"},
    ),
    "toi1130b": (
        "toi1130b_all",
        {100: R1 / "configs/TOI1130b_cap10k_100bar.yaml", 1000: R2 / "configs/TOI1130b_cap10k_1000bar.yaml"},
    ),
    "w39b": (
        "wasp39b_all",
        {100: R2 / "configs/W39b_survey_cap10k_100bar.yaml", 1000: R2 / "configs/W39b_survey_cap10k_1000bar.yaml"},
    ),
    "tres4b": (
        "tres4b_all",
        {100: R2 / "configs/tres4b_survey_100bar.yaml", 1000: R2 / "configs/tres4b_survey_1000bar.yaml"},
    ),
}
NU_MIN = 826.0  # cm^-1 (12.1 um): a 1-12 um comparison on every planet
TINT = 300.0  # K: the raised Tint prior's floor
LOG10KAPPA0 = -4.0  # the log10 kappa prior's floor, cm^2/g
LOG10GAMMA = float(np.log10(2.0))  # the log10 gamma prior's top
KAPPA_STEP = 0.1  # dex
T_CHEM_MAX_K = 6000.0  # top of the NASA-9 upper segment


def main():
    """Solve one planet's cold-corner column at the chosen bottom and save it as one npz."""
    ap = argparse.ArgumentParser()
    ap.add_argument("planet", choices=sorted(PLANETS))
    ap.add_argument("bottom", type=int, choices=[100, 1000])
    ap.add_argument("--lnkzz", type=float, required=True)
    ap.add_argument("--lnz", type=float, required=True)
    ap.add_argument("--build-only", action="store_true")
    args = ap.parse_args()

    from retrieval_framework import config_schema as C
    from retrieval_framework.run_setup import export_runtime, load_spec

    spec_name, deep = PLANETS[args.planet]
    spec = load_spec(f"runs/survey/{spec_name}.yaml")
    export_runtime(
        replace(spec.runtime, solver="fast", xla_flags=SINGLE_THREAD, gpu_memory_fraction=None, bt_buffers=None)
    )
    vcfg = str(deep[args.bottom])
    cfg = replace(spec.cfg, vulcan_cfg_name=vcfg, nu_min=NU_MIN)
    C.export_network(cfg)
    import jax.numpy as jnp
    from retrieval_framework import retrieval_forward as RF

    t0 = time.time()
    fwd = RF.build_retrieval_forward(cfg)
    chem = fwd.chem
    p = np.asarray(chem.p_bar)
    print(
        f"build {time.time() - t0:.1f}s; cfg {vcfg}; nz {chem.nz}; p {p[0]:.4g}..{p[-1]:.4g} bar; "
        f"RT {fwd.p_art_bar.max():.3g}..{fwd.p_art_bar.min():.3g} bar, {fwd.wl_um.size} bands "
        f"{fwd.wl_um.min():.3f}-{fwd.wl_um.max():.3f} um; chem_extras {C.chem_extras(cfg)}; "
        f"tp params {fwd.tp_model.n_params}; T window {fwd.tp_model.T_min}-{fwd.tp_model.T_max} K",
        flush=True,
    )
    compo = np.asarray(chem.prep_pv.__self__.compo_run, dtype=np.float64)  # the runner basis atom_ini is summed in
    print(f"compo_run {compo.shape}; atom_list {chem.atom_list}", flush=True)
    if args.build_only:
        return 0

    tirr = float(cfg.prior_Tirr[0])
    p_art = np.asarray(fwd.p_art_bar)
    tmin, tmax = fwd.tp_model.T_min, fwd.tp_model.T_max
    LNZ, lnkzz, tint = args.lnz, args.lnkzz, TINT
    for _ in range(1):
        label = f"corner_lnK{lnkzz:+.2f}"
        out = R3 / "res" / f"{args.planet}_{args.bottom}_{label}_lnZ{LNZ:+.1f}.npz"
        if out.exists():
            continue
        log10kappa = LOG10KAPPA0
        while True:
            tp = np.array([tirr, log10kappa, LOG10GAMMA, tint])
            T_art = np.asarray(fwd.tp_model.eval(jnp.asarray(tp), jnp.asarray(p_art)))
            in_window_art = bool(np.all((T_art >= tmin) & (T_art <= tmax)))
            if in_window_art:
                break
            print(
                f"log10 kappa {log10kappa:.2f}: ART-grid T {T_art.min():.0f}-{T_art.max():.0f} K leaves the window",
                flush=True,
            )
            log10kappa = round(log10kappa + KAPPA_STEP, 6)
        T = np.asarray(fwd.tp_model.eval(jnp.asarray(tp), jnp.asarray(p)))
        T_100_1000 = np.asarray(fwd.tp_model.eval(jnp.asarray(tp), jnp.asarray([100.0, 1000.0])))
        print(
            f"corner: Tirr {tirr:.1f} K, log10 kappa {log10kappa:.2f}, log10 gamma {LOG10GAMMA:.4f}, "
            f"Tint {tint:.0f} K; "
            f"T(100 bar) {T_100_1000[0]:.0f} K, T(1000 bar) {T_100_1000[1]:.0f} K; ART-grid T "
            f"{T_art.min():.0f}-{T_art.max():.0f} K",
            flush=True,
        )
        in_window_col = bool(np.all((T >= tmin) & (T <= tmax)))
        in_chem_range = bool(np.all((T >= tmin) & (T <= T_CHEM_MAX_K)))
        th = jnp.asarray(np.concatenate([[LNZ, 0.0, lnkzz, 0.0], tp]))
        t1 = time.time()
        y1, cd1 = chem.converged_y(th.at[0].set(0.0), return_conv_diag=True, allow_uncertified=True)
        s1 = time.time() - t1
        print(
            f"{label} stage1 {s1:.0f}s cert {bool(np.asarray(cd1.conv_normal) > 0.5)} acc {int(cd1.accept_count)} "
            f"term {int(cd1.termination_reason)}; T {T.min():.0f}-{T.max():.0f} K (bottom {T[0]:.0f} K); window "
            f"ART/column/chem {in_window_art}/{in_window_col}/{in_chem_range}",
            flush=True,
        )
        t2 = time.time()
        y2, cd2 = chem.converged_y(
            th, warm_y=y1, lnZ_ref=0.0, c_o_ref=0.0, s_o_ref=0.0, return_conv_diag=True, allow_uncertified=True
        )
        s2 = time.time() - t2
        y2 = np.asarray(y2)
        pv = chem.prep_pv(th)
        y_eq = np.asarray(pv.y_ini)
        atom_ini = np.asarray(pv.atom_ini, dtype=np.float64)
        fin = bool(np.all(np.isfinite(y2)))
        atom_rel = (y2 @ compo).sum(axis=0) / atom_ini - 1.0 if fin else np.full(atom_ini.shape, np.nan)
        depth = np.full(fwd.wl_um.size, np.nan)
        if fin:
            aux = fwd.aux_from_y(jnp.asarray(y2), th)
            depth = np.asarray(fwd.rt_depth(aux, 0.0, None))
        cert = bool(np.asarray(cd2.conv_normal) > 0.5)
        np.savez(
            out,
            p_bar=p,
            T=T,
            p_art_bar=p_art,
            T_art=T_art,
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
            conv_branch=int(cd2.conv_branch),
            accept_count=int(cd2.accept_count),
            termination_reason=int(cd2.termination_reason),
            longdy=float(np.asarray(cd2.longdy)),
            cell_species=int(cd2.cell_species),
            cell_layer=int(cd2.cell_layer),
            stage1_certified=bool(np.asarray(cd1.conv_normal) > 0.5),
            stage1_accept=int(cd1.accept_count),
            stage1_term=int(cd1.termination_reason),
            stage1_longdy=float(np.asarray(cd1.longdy)),
            stage1_s=s1,
            stage2_s=s2,
            finite=fin,
            y_min=float(np.nanmin(y2)),
            n_negative=int(np.sum(y2 < 0)),
            atom_rel=atom_rel,
            atom_ini=atom_ini,
            in_window_art=in_window_art,
            in_window_col=in_window_col,
            in_chem_range=in_chem_range,
            T_min=tmin,
            T_max=tmax,
            vulcan_cfg=vcfg,
            log10kappa=log10kappa,
            T_100_1000=T_100_1000,
        )
        print(
            f"{label} lnZ {LNZ:+.1f} stage2 {s2:.0f}s cert {cert} branch {int(cd2.conv_branch)} acc "
            f"{int(cd2.accept_count)} term {int(cd2.termination_reason)} longdy {float(np.asarray(cd2.longdy)):.3g} "
            f"finite {fin} ymin {float(np.nanmin(y2)):.3g} atom_rel max {np.nanmax(np.abs(atom_rel)):.2e}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
