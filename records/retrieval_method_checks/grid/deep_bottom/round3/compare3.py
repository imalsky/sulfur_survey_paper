"""Compare round 3's cold-corner columns, 100 against 1000 bar: round 2's compare2.py on round3/res.

Usage (from the vulcan-retrieval root): python scratch/deep_bottom/round3/compare3.py
Reads round3/res/*.npz; writes round3/summary3.json and round3/summary3.txt.
"""

import json
from pathlib import Path

import numpy as np

R1 = Path("scratch/deep_bottom")
R2 = R1 / "round3"
SPECIES = ["CH4", "CO", "H2O", "NH3", "CO2", "SO2", "H2S"]
P_LO, P_HI = 1e-4, 0.1  # bar: the photosphere window
X_MIN = 1e-5  # a species is compared where either model has it above this
QUENCH_DEX = 0.1  # departure from the local equilibrium that marks the quench level
X_EQ_BOTTOM = 1e-6  # bottom-layer equilibrium test over the seven species above this in equilibrium
R_BIN = 100.0
WL_LO, WL_HI = 1.0, 12.0  # um
T_RT_MAX = 2980.0  # K: the opacity window's top, inset
T_FLAG = 4000.0  # K
COUNT_MAX = 10000
TINY = 1e-300


def mix(d, key):
    """Return the gas-phase mixing ratios of array `key` in `d`, normalised to sum to 1 in each layer."""
    y = d[key] * d["gas_mask"][None, :]
    return y / y.sum(axis=1, keepdims=True)


def quench_p(p, ratio, ratio_eq):
    """Deepest pressure, walking up from the bottom, where the column leaves equilibrium by QUENCH_DEX."""
    off = np.abs(np.log10(np.maximum(ratio, TINY) / np.maximum(ratio_eq, TINY))) > QUENCH_DEX
    k = int(np.argmax(off)) if off.any() else None
    return (float(p[k]) if k is not None else None), bool(off[0])


def binned(wl, depth):
    """Return the bin centres and the mean transit depth in each log-spaced wavelength bin of resolution R_BIN."""
    edges = np.exp(np.arange(np.log(WL_LO), np.log(WL_HI) + 1.0 / R_BIN, 1.0 / R_BIN))
    idx = np.digitize(wl, edges) - 1
    out = np.array([depth[idx == i].mean() if np.any(idx == i) else np.nan for i in range(len(edges) - 1)])
    return 0.5 * (edges[1:] + edges[:-1]), out


def column_state(d):
    """Return the quench levels, bottom-layer equilibrium state and solver health of one saved column."""
    sp = list(d["species"])
    x, xe = mix(d, "y"), mix(d, "y_eq")
    q = quench_p(
        d["p_bar"], x[:, sp.index("CH4")] / x[:, sp.index("CO")], xe[:, sp.index("CH4")] / xe[:, sp.index("CO")]
    )
    bot = {
        s: float(np.log10(max(x[0, sp.index(s)], TINY) / max(xe[0, sp.index(s)], TINY)))
        for s in SPECIES
        if xe[0, sp.index(s)] > X_EQ_BOTTOM
    }
    worst = max(bot, key=lambda s: abs(bot[s]))
    qn = quench_p(d["p_bar"], x[:, sp.index("NH3")], xe[:, sp.index("NH3")])
    return {
        "quench_NH3_bar": qn[0],
        "bottom_NH3_off": qn[1],
        "bottom_in_eq": (not q[1]) and (not qn[1]) and abs(bot[worst]) <= QUENCH_DEX,
        "quench_CH4CO_bar": q[0],
        "bottom_CH4CO_off": q[1],
        "bottom_max_dex_from_eq": abs(bot[worst]),
        "bottom_worst_species": worst,
        "T_bottom_K": float(d["T"][0]),
        "p_bottom_bar": float(d["p_bar"][0]),
        "certified": bool(d["certified"]),
        "conv_branch": int(d["conv_branch"]),
        "accept": int(d["accept_count"]),
        "term": int(d["termination_reason"]),
        "longdy": float(d["longdy"]),
        "stage1_certified": bool(d["stage1_certified"]),
        "stage1_accept": int(d["stage1_accept"]),
        "stage1_term": int(d["stage1_term"]),
        "stage1_longdy": float(d["stage1_longdy"]),
        "solve_s": float(d["stage1_s"] + d["stage2_s"]),
        "finite": bool(d["finite"]),
        "n_negative": int(d["n_negative"]),
        "y_min": float(d["y_min"]),
        "atom_rel_max": float(np.nanmax(np.abs(d["atom_rel"]))),
        "T_art_max_K": float(d["T_art"].max()),
        "in_window_art": bool(d["in_window_art"]),
        "in_chem_range": bool(d["in_chem_range"]),
        "log10kappa": float(d["log10kappa"]),
        "T_100bar_K": float(d["T_100_1000"][0]),
        "T_1000bar_K": float(d["T_100_1000"][1]),
    }


def pair(a, b):
    """Metrics of the shallow column a against the deep column b on a's layers."""
    sp = list(a["species"])
    n_extra = len(b["p_bar"]) - len(a["p_bar"])
    assert np.allclose(b["p_bar"][n_extra:], a["p_bar"], rtol=1e-10)
    p = a["p_bar"]
    xa, xb = mix(a, "y"), mix(b, "y")[n_extra:]
    sel = (p >= P_LO) & (p <= P_HI)
    dlog = {}
    for s in SPECIES:
        i = sp.index(s)
        keep = sel & ((xa[:, i] > X_MIN) | (xb[:, i] > X_MIN))
        dlog[s] = float(np.max(np.abs(np.log10(xb[keep, i] / xa[keep, i])))) if keep.any() else None
    wlb, da = binned(a["wl_um"], a["depth"])
    _, db = binned(b["wl_um"], b["depth"])
    dd = (db - da) * 1e6
    ok = np.isfinite(dd)
    k = int(np.nanargmax(np.abs(dd))) if ok.any() else 0
    return {
        "R100_max_abs_ddepth_ppm": float(np.abs(dd[k])) if ok.any() else None,
        "R100_max_at_um": float(wlb[k]),
        "R100_rms_ddepth_ppm": float(np.sqrt(np.mean(dd[ok] ** 2))) if ok.any() else None,
        "max_dlog10X_photosphere": dlog,
    }


def main():
    """Compare the paired columns, write summary3.json and summary3.txt and print the text."""
    files = {f.stem: f for f in sorted((R2 / "res").glob("*.npz")) if not f.stem.startswith("diag_")}
    state = {k: column_state(np.load(f)) for k, f in files.items()}
    rows = []
    for k in files:
        planet, bottom, rest = k.split("_", 2)
        deeper = {"10": "100", "100": "1000"}.get(bottom)
        kb = f"{planet}_{deeper}_{rest}"
        if deeper and kb in files:
            r = {"case": f"{planet} {rest}", "pair": f"{bottom}/{deeper}"}
            r.update(pair(np.load(files[k]), np.load(files[kb])))
            r["shallow"], r["deep"] = state[k], state[kb]
            rows.append(r)
    # reproducibility: round 2's 100-bar columns against round 1's
    repro = []
    for k in files:
        planet, bottom, rest = k.split("_", 2)
        f1 = R1 / "res" / f"{k}.npz"
        if bottom == "100" and f1.exists():
            a, b = np.load(f1), np.load(files[k])
            d = pair(a, b)
            repro.append(
                {
                    "column": k,
                    "R100_max_abs_ddepth_ppm": d["R100_max_abs_ddepth_ppm"],
                    "max_dlog10X": max(v for v in d["max_dlog10X_photosphere"].values() if v is not None),
                }
            )
    json.dump({"pairs": rows, "columns": state, "repro_vs_round1": repro}, open(R2 / "summary3.json", "w"), indent=1)

    out = []
    out.append(
        "PAIRS (shallow vs deep). dlog = max|dlog10 X| over 1e-4..0.1 bar where X>1e-5 in either; '-' none above."
    )
    out.append(
        "q = CH4/CO quench p (bar), * = bottom layer itself >0.1 dex off; bot = bottom layer max dex from eq (species)"
    )
    hdr = f"{'case':28s} {'pair':8s} {'R100max ppm (um)':17s} {'rms':>6s}  " + " ".join(f"{s:>5s}" for s in SPECIES)
    out.append(hdr + "   cert s/d  q shallow|deep        bot shallow|deep             Tbot s/d K")
    for r in rows:
        dl = r["max_dlog10X_photosphere"]
        s, d = r["shallow"], r["deep"]

        def fq(c):
            return ("none" if c["quench_CH4CO_bar"] is None else f"{c['quench_CH4CO_bar']:.3g}") + (
                "*" if c["bottom_CH4CO_off"] else ""
            )

        rm = r["R100_max_abs_ddepth_ppm"]
        out.append(
            f"{r['case']:28s} {r['pair']:8s} {rm if rm is None else round(rm, 1)!s:>8s} ({r['R100_max_at_um']:5.2f})  "
            f"{r['R100_rms_ddepth_ppm'] or float('nan'):6.1f}  "
            + " ".join(f"{dl[x]:5.2f}" if dl[x] is not None else "    -" for x in SPECIES)
            + f"   {int(s['certified'])}/{int(d['certified'])}    {fq(s):>8s}|{fq(d):<8s}  "
            f"{s['bottom_max_dex_from_eq']:5.2f}({s['bottom_worst_species']:4s})|{d['bottom_max_dex_from_eq']:5.2f}({d['bottom_worst_species']:4s})"
            f"  {s['T_bottom_K']:5.0f}/{d['T_bottom_K']:5.0f}"
        )
    out.append("")
    out.append(
        "BOTTOM: quench levels (bar; * = bottom layer >0.1 dex off) and the bottom-in-equilibrium verdict "
        "(CH4/CO, NH3 and every one of the seven species with X_eq > 1e-6 within 0.1 dex)"
    )
    for k, c in state.items():

        def fq2(v, off):
            return ("none" if v is None else f"{v:.3g}") + ("*" if off else "")

        out.append(
            f"{k:40s} CH4/CO {fq2(c['quench_CH4CO_bar'], c['bottom_CH4CO_off']):>8s}  NH3 "
            f"{fq2(c['quench_NH3_bar'], c['bottom_NH3_off']):>8s}  bottom in eq: {c['bottom_in_eq']}"
        )
    out.append("")
    out.append("COLUMNS: bottom T, certification and health. cap = accepted steps reached count_max or term 3.")
    out.append(
        f"{'column':34s} {'Tbot K':>7s} {'TartMax':>7s} win cert br {'acc':>5s} term {'longdy':>9s}  "
        f"s1:cert acc term  fin neg {'atom_rel':>8s} solve_s flags"
    )
    for k, c in state.items():
        flags = []
        if c["T_bottom_K"] > T_RT_MAX:
            flags.append(">2980")
        if c["T_bottom_K"] > T_FLAG:
            flags.append(">4000")
        if not c["in_chem_range"]:
            flags.append(">6000(chem range)")
        if c["accept"] >= COUNT_MAX or c["term"] == 3 or c["stage1_accept"] >= COUNT_MAX or c["stage1_term"] == 3:
            flags.append("cap")
        if not c["finite"] or c["n_negative"]:
            flags.append("BAD-DENSITY")
        out.append(
            f"{k:34s} {c['T_bottom_K']:7.0f} {c['T_art_max_K']:7.0f} {int(c['in_window_art']):3d} "
            f"{int(c['certified']):4d} "
            f"{c['conv_branch']:2d} {c['accept']:5d} {c['term']:4d} {c['longdy']:9.3g}  "
            f"{int(c['stage1_certified']):5d} {c['stage1_accept']:5d} {c['stage1_term']:4d}  {int(c['finite']):3d} "
            f"{c['n_negative']:3d} {c['atom_rel_max']:8.1e} {c['solve_s']:7.0f} {' '.join(flags)}"
        )
    out.append("")
    out.append("REPRODUCIBILITY: round 2 100-bar columns against round 1's same columns")
    for r in repro:
        out.append(
            f"{r['column']:34s} R100 max {r['R100_max_abs_ddepth_ppm']:.3g} ppm, max dlog10X {r['max_dlog10X']:.3g}"
        )
    out.append("")
    out.append("FAILED: columns whose log ends in an exception (no npz written)")
    for log in sorted((R2 / "logs").glob("*_Z*.log")):
        txt = log.read_text()
        if "Traceback" in txt:
            s1 = [ln for ln in txt.splitlines() if " stage1 " in ln]
            err = [ln for ln in txt.splitlines() if ln.startswith(("ValueError", "RuntimeError", "FloatingPointError"))]
            out.append(f"{log.stem}: {s1[-1] if s1 else 'no stage 1 line'} | {err[-1][:160] if err else 'see log'}")
    text = "\n".join(out)
    (R2 / "summary3.txt").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
