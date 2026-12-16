"""Measure the fixed-O C/O map's b_z bound on converged stage-1 columns over a case's T-P prior.

Usage (from the vulcan-retrieval root):
    python scratch/co_bound/co_bound.py SPEC OUT.json [--part K/N] [--list] [--extra]
Stage 1 is the production cold solve at baseline composition (lnZ = c_o = s_o = 0) at the draw's own T-P and lnKzz.
--extra runs the guard test (a traced solve past the bound) and warm-anchor ceilings on two draws instead.
"""

import argparse
import json
import sys
import time
from dataclasses import replace

import numpy as np

PRIOR_LOG10KAPPA = (-4.0, 2.0)
PRIOR_LOG10GAMMA = (-3.0, float(np.log10(2.0)))
PRIOR_TINT = (100.0, 800.0)
N_TP_POOL = 20000
N_SCREEN = 400
SEED = 20261210
EDGE = 4.605170185988091  # lnZ and s_o prior half-width in every survey spec
CO_GRID = np.arange(0.0, 1.2, 0.002)
SINGLE_THREAD = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"


def layer_ratio(y, n_o, cmask, omask):
    """Return, per layer, the oxygen in species without carbon divided by the oxygen in carbon-bearing species."""
    oc = (y * (n_o * cmask)[None, :]).sum(axis=1)
    oo = (y * (n_o * omask)[None, :]).sum(axis=1)
    return oo / oc


# size-limit-ok: a one-off record script, kept whole as it ran
def main():
    """Solve stage-1 columns for T-P draws of one spec and write the b_z bound of each to a JSON file."""
    ap = argparse.ArgumentParser()
    ap.add_argument("spec")
    ap.add_argument("out")
    ap.add_argument("--part", default="0/1")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--extra", action="store_true")
    ap.add_argument("--random-seed", type=int, default=None, help="solve random prior draws (T-P and lnKzz) instead")
    ap.add_argument("--deadline", type=float, default=None, help="epoch seconds: start no solve after it")
    args = ap.parse_args()

    from retrieval_framework import config_schema as C, provenance
    from retrieval_framework.run_setup import export_runtime, load_spec

    spec = load_spec(args.spec)
    export_runtime(
        replace(spec.runtime, solver="fast", xla_flags=SINGLE_THREAD, gpu_memory_fraction=None, bt_buffers=None)
    )
    cfg = spec.cfg
    C.export_network(cfg)
    from vulcan_forward import vulcan_chem
    import jax
    import jax.numpy as jnp
    from retrieval_framework import tp_profile

    tpm = tp_profile.build_tp_model(cfg)
    extras = C.chem_extras(cfg)
    assert tpm.n_params == 4 and extras == ("s_o",), (tpm.n_params, extras)
    t0 = time.time()
    chem = vulcan_chem.build_chem_model(cfg.profile(), tp_eval=tpm.eval, n_tp_params=tpm.n_params, chem_extras=extras)
    t_build = time.time() - t0
    p = np.asarray(chem.p_bar)
    lp = np.log10(p)
    order = np.argsort(lp)
    n_chem = 4

    compo = np.asarray(chem.compo_array, dtype=np.float64)
    al = list(chem.atom_list)
    n_o = compo[:, al.index("O")]
    cmask = (compo[:, al.index("C")] > 0).astype(float)
    smask = (compo[:, al.index("S")] > 0).astype(float)
    omask = ((compo[:, al.index("O")] > 0) & (compo[:, al.index("C")] == 0)).astype(float)
    y0 = np.asarray(chem.y0)
    co_engine = float((y0 @ compo[:, al.index("C")]).sum() / (y0 @ compo[:, al.index("O")]).sum())

    def theta_of(tp, lnkzz, lnz=0.0, c_o=0.0, s_o=0.0):
        return jnp.asarray(np.concatenate([[lnz, c_o, lnkzz, s_o], np.asarray(tp, float)]))

    def bound(y, s_o=0.0, mask=None):
        ys = y * np.exp(s_o * smask)[None, :]
        r = layer_ratio(ys, n_o, cmask, omask)
        if mask is not None:
            r = r[mask]
        return float(np.log1p(np.nanmin(r)))

    # T-P pool from the stated priors; the window check on the chemistry grid, which spans the ART grid.
    rng = np.random.default_rng(SEED)
    tirr_lo, tirr_hi = cfg.prior_Tirr
    pool = np.column_stack(
        [
            rng.uniform(tirr_lo, tirr_hi, N_TP_POOL),
            rng.uniform(*PRIOR_LOG10KAPPA, N_TP_POOL),
            rng.uniform(*PRIOR_LOG10GAMMA, N_TP_POOL),
            rng.uniform(*PRIOR_TINT, N_TP_POOL),
        ]
    )
    pcheck = np.concatenate([p, np.logspace(lp.min(), lp.max(), 400)])
    ev = jax.jit(jax.vmap(lambda tp: tpm.eval(tp, jnp.asarray(pcheck))))

    def valid(tps):
        T = np.asarray(ev(jnp.asarray(np.atleast_2d(tps))))
        return np.all(np.isfinite(T) & (T >= tpm.T_min) & (T <= tpm.T_max), axis=1), T

    ok, Tp = valid(pool)
    frac_valid = float(ok.mean())
    pool, Tp = pool[ok], Tp[ok]
    sel = (pcheck >= 1e-4) & (pcheck <= 1.0)
    Tmean = Tp[:, sel].mean(axis=1)
    i1, i4 = np.argmin(np.abs(pcheck - 1.0)), np.argmin(np.abs(pcheck - 1e-4))

    teq_s2 = tirr_lo / 0.4  # the specs' Tirr prior is [0.4, 1.4] x sqrt(2) Teq
    nominal = np.array([teq_s2, -2.0, -0.5, 300.0])  # kappa, gamma, Tint: my choice, not a spec value
    if not valid(nominal)[0][0]:
        nominal = pool[np.argmin(np.abs(pool[:, 0] - teq_s2) / teq_s2 + np.abs(pool[:, 1] + 2.0) / 6.0)]

    # Equilibrium screen: the seed column of N_SCREEN pool draws at baseline composition, no solve.
    scr = pool[rng.choice(len(pool), size=min(N_SCREEN, len(pool)), replace=False)]
    seed_fn = jax.jit(jax.vmap(lambda th: chem.prep_pv(th).y_ini))
    th_scr = jnp.asarray(np.column_stack([np.zeros((len(scr), 4)), scr]))
    Yeq = np.concatenate([np.asarray(seed_fn(th_scr[i : i + 50])) for i in range(0, len(scr), 50)])
    eqb = np.array([min(bound(y, s) for s in (-EDGE, 0.0, EDGE)) for y in Yeq])
    srt = np.argsort(eqb)

    # Hot deep, cool top: low Tirr with a hot interior.
    cand = np.flatnonzero((pool[:, 0] < tirr_lo + 0.2 * (tirr_hi - tirr_lo)) & (pool[:, 3] > 650.0))
    if not len(cand):
        cand = np.arange(len(pool))
    designed = pool[cand[np.argmax(Tp[cand, i1] - Tp[cand, i4])]]

    kz_lo, kz_hi = float(cfg.prior_lnKzz[0]), float(cfg.prior_lnKzz[1])
    draws = [
        ("nominal", nominal, 0.0),
        ("hottest", pool[np.argmax(Tmean)], 0.0),
        ("coolest", pool[np.argmin(Tmean)], 0.0),
        ("high_kappa", pool[np.argmax(pool[:, 1])], 0.0),
        ("low_kappa", pool[np.argmin(pool[:, 1])], 0.0),
        ("screen1", scr[srt[0]], 0.0),
        ("screen2", scr[srt[1]], 0.0),
        ("hotdeep_cooltop", designed, 0.0),
        ("hotdeep_cooltop_highKzz", designed, kz_hi),
        ("screen1_highKzz", scr[srt[0]], kz_hi),
        ("coolest_lowKzz", pool[np.argmin(Tmean)], kz_lo),
        ("nominal_highKzz", nominal, kz_hi),
        ("nominal_lowKzz", nominal, kz_lo),
    ]
    if args.random_seed is not None:
        rr = np.random.default_rng(args.random_seed)
        draws = [(f"random{j}", pool[rr.integers(len(pool))], float(rr.uniform(kz_lo, kz_hi))) for j in range(60)]
    k_part, n_part = (int(s) for s in args.part.split("/"))
    head = {
        "spec": args.spec,
        "vulcan_cfg": cfg.vulcan_cfg_name,
        "baseline_c_to_o_engine": co_engine,
        "baseline_c_to_o_provenance": float(provenance.baseline_c_to_o(cfg.vulcan_cfg_name)),
        "build_column_bound": float(chem.co_bz_bound),
        "build_s": t_build,
        "tp_valid_fraction": frac_valid,
        "screen_eq_bound_min_over_s_o": float(eqb.min()),
        "screen_eq_bound_quantiles_5_50_95": np.quantile(eqb, [0.05, 0.5, 0.95]).tolist(),
        "screen_n": len(eqb),
        "rows": [],
    }
    print(
        f"build {t_build:.1f}s; valid T-P {frac_valid:.3f}; C/O engine {co_engine:.5f}; screen eq min {eqb.min():+.4f}",
        flush=True,
    )
    if args.list:
        for k, (lab, tp, lk) in enumerate(draws):
            print(k, lab, np.round(tp, 3), round(lk, 3))
        return 0

    sidx = chem.sidx
    iCO, iCO2, iCH4, iH2O = sidx["CO"], sidx["CO2"], sidx["CH4"], sidx["H2O"]
    ph = (p >= 1e-4) & (p <= 1.0)

    def describe(y, T):
        r = layer_ratio(y, n_o, cmask, omask)
        k = int(np.nanargmin(r))
        ctot = y[k, iCO] + y[k, iCO2] + y[k, iCH4]
        b_s = {f"{s:+.2f}": bound(y, s) for s in (-EDGE, EDGE)}
        return {
            "bound": bound(y),
            "bound_min_over_s_o": min([bound(y), *b_s.values()]),
            "bound_s_o_edges": b_s,
            "bound_photosphere": bound(y, mask=ph),
            "p_bind_bar": float(p[k]),
            "T_bind_K": float(T[k]),
            "co2_share_bind": float(y[k, iCO2] / ctot),
            "ch4_share_bind": float(y[k, iCH4] / ctot),
            "h2o_over_co_bind": float(y[k, iH2O] / y[k, iCO]),
            "engine_margin": float(chem.co_bz_margin(y)),
        }

    wok = jax.jit(
        jax.vmap(lambda th, y, lz, co, so: chem.warm_start_ok(th, y, lz, co, so), in_axes=(0, None, None, None, None))
    )

    def ceilings(y, tp, lnkzz, refs=(0.0, 0.0, 0.0)):
        """The engine's own start test on a c_o grid, at each lnZ and s_o corner: the largest c_o that starts."""
        out = {}
        for lz in (-EDGE, 0.0, EDGE):
            for so in (-EDGE, 0.0, EDGE):
                ths = jnp.asarray(
                    np.column_stack(
                        [
                            np.full(len(CO_GRID), lz),
                            CO_GRID,
                            np.full(len(CO_GRID), lnkzz),
                            np.full(len(CO_GRID), so),
                            np.tile(tp, (len(CO_GRID), 1)),
                        ]
                    )
                )
                okv = np.asarray(wok(ths, jnp.asarray(y), *refs))
                bad = np.flatnonzero(np.logical_not(okv) & (CO_GRID >= refs[1]))
                out[f"lnZ{lz:+.1f}_s{so:+.1f}"] = float(CO_GRID[bad[0]] - 0.002) if len(bad) else None
        return out

    def T_at(T, lg):
        return float(np.interp(lg, lp[order], T[order]))

    def stage1(tp, lk):
        th = theta_of(tp, lk)
        T = np.asarray(tpm.eval(jnp.asarray(tp), jnp.asarray(p)))
        y_eq = np.asarray(chem.prep_pv(th).y_ini)
        t1 = time.time()
        y1, cd = chem.converged_y(th, return_conv_diag=True, allow_uncertified=True)
        return th, T, y_eq, np.asarray(y1), cd, time.time() - t1

    rows = []
    if not args.extra:
        for k in range(k_part, len(draws), n_part):
            if args.deadline is not None and time.time() > args.deadline:
                break
            lab, tp, lk = draws[k]
            th, T, y_eq, y1, cd, dt = stage1(tp, lk)
            fin = bool(np.all(np.isfinite(y1)))
            row = {
                "label": lab,
                "tp": np.asarray(tp).tolist(),
                "lnKzz": lk,
                "T_1bar": T_at(T, 0.0),
                "T_1mbar": T_at(T, -3.0),
                "T_min": float(T.min()),
                "T_max": float(T.max()),
                "solve_s": dt,
                "certified": bool(np.asarray(cd.conv_normal) > 0.5),
                "accept_count": int(np.asarray(cd.accept_count)),
                "termination_reason": int(np.asarray(cd.termination_reason)),
                "converged": describe(y1, T) if fin else None,
                "equilibrium": describe(y_eq, T),
                "ceilings_engine_test": ceilings(y1, tp, lk) if fin and args.random_seed is None else None,
            }
            rows.append(row)
            json.dump({**head, "rows": rows}, open(args.out, "w"), indent=1)
            c = row["converged"] or {}
            print(
                f"{lab:24s} T1bar {row['T_1bar']:7.1f} cert {row['certified']} acc {row['accept_count']:5d} {dt:6.1f}s "
                f"bound {c.get('bound', np.nan):+.3f} min_s {c.get('bound_min_over_s_o', np.nan):+.3f} "
                f"eq {row['equilibrium']['bound']:+.3f} p_bind {c.get('p_bind_bar', np.nan):.1e}",
                flush=True,
            )
        return 0

    # --extra: guard test and warm-anchor ceilings.
    solve_j = jax.jit(
        lambda th, y, lz, co, so: chem.converged_y(
            th, warm_y=y, lnZ_ref=lz, c_o_ref=co, s_o_ref=so, return_conv_diag=True
        )
    )

    def cd_dict(cd):
        return {
            "conv_normal": bool(np.asarray(cd.conv_normal) > 0.5),
            "accept_count": int(np.asarray(cd.accept_count)),
            "termination_reason": int(np.asarray(cd.termination_reason)),
            "longdy": float(np.asarray(cd.longdy)),
        }

    for k in (0, 5):
        lab, tp, lk = draws[k]
        th, T, y_eq, y1, cd1, dt = stage1(tp, lk)
        b = bound(y1)
        row = {"label": lab, "tp": np.asarray(tp).tolist(), "T_1bar": T_at(T, 0.0), "stage1_bound": b, "tests": {}}
        for name, c_o in (("past_bound_+0.01", b + 0.01), ("inside_bound_-0.05", b - 0.05), ("edge_0.24", 0.24)):
            t1 = time.time()
            y2, cd2 = solve_j(theta_of(tp, lk, c_o=c_o), jnp.asarray(y1), 0.0, 0.0, 0.0)
            y2 = np.asarray(y2)
            row["tests"][name] = {
                "c_o": c_o,
                **cd_dict(cd2),
                "finite": bool(np.all(np.isfinite(y2))),
                "s": time.time() - t1,
                "bound_after": bound(y2) if np.all(np.isfinite(y2)) else None,
            }
            print(lab, name, row["tests"][name], flush=True)
        # Warm anchors: a stage-2 column converged at (lnZ, c_o) and the absolute c_o it can still reach.
        row["anchors"] = {}
        for lz, co in ((EDGE, 0.24), (EDGE, 0.0), (-EDGE, 0.24), (0.0, 0.24)):
            y2, cd2 = solve_j(theta_of(tp, lk, lnz=lz, c_o=co), jnp.asarray(y1), 0.0, 0.0, 0.0)
            y2 = np.asarray(y2)
            fin = bool(np.all(np.isfinite(y2)))
            a = {**cd_dict(cd2), "finite": fin}
            if fin:
                a["bound_increment"] = bound(y2)
                a["absolute_ceiling"] = co + bound(y2)
                a["absolute_ceiling_min_over_s_o"] = co + min(bound(y2, s) for s in (-EDGE, 0.0, EDGE))
                a["describe"] = describe(y2, T)
            row["anchors"][f"lnZ{lz:+.2f}_co{co:+.2f}"] = a
            print(lab, "anchor", lz, co, {kk: v for kk, v in a.items() if kk != "describe"}, flush=True)
        rows.append(row)
        json.dump({**head, "rows": rows}, open(args.out, "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
