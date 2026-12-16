"""Compare the 10-bar and 100-bar bottoms case by case: photospheric mixing ratios, spectra and quench levels.

Usage (from the vulcan-retrieval root): python scratch/deep_bottom/compare.py
Reads scratch/deep_bottom/res/*.npz, writes scratch/deep_bottom/summary.json and prints a table.
"""

import json
from pathlib import Path

import numpy as np

HERE = Path("scratch/deep_bottom")
SPECIES = ["H2O", "CO", "CO2", "CH4", "NH3", "HCN", "SO2", "H2S", "COS", "CS2"]  # COS is the network's OCS
P_LO, P_HI = 1e-4, 0.1  # bar: the photosphere window of the comparison
X_FLOOR = 1e-10  # mixing ratios below this in both models are not compared (no spectral weight)
QUENCH_DEX = 0.1  # departure from the local equilibrium that marks the quench level
R_BIN = 100.0
WL_LO, WL_HI = 1.0, 12.0  # um


def mix(d, key):
    """Return the gas-phase mixing ratios of array `key` in `d`, normalised to sum to 1 in each layer."""
    y = d[key] * d["gas_mask"][None, :]
    return y / y.sum(axis=1, keepdims=True)


def quench_p(p, ratio, ratio_eq):
    """Deepest pressure, walking up from the bottom, where the column leaves equilibrium by QUENCH_DEX."""
    off = np.abs(np.log10(ratio / ratio_eq)) > QUENCH_DEX
    k = int(np.argmax(off)) if off.any() else None
    return (float(p[k]) if k is not None else None), bool(off[0])


def binned(wl, depth):
    """Return the bin centres and the mean transit depth in each log-spaced wavelength bin of resolution R_BIN."""
    edges = np.exp(np.arange(np.log(WL_LO), np.log(WL_HI) + 1.0 / R_BIN, 1.0 / R_BIN))
    idx = np.digitize(wl, edges) - 1
    out = np.array([depth[idx == i].mean() if np.any(idx == i) else np.nan for i in range(len(edges) - 1)])
    return 0.5 * (edges[1:] + edges[:-1]), out


def main():
    """Compare each 10-bar case with its 100-bar partner, write summary.json and print the table."""
    rows = []
    for f10 in sorted((HERE / "res").glob("*_10_*.npz")):
        f100 = Path(str(f10).replace("_10_", "_100_"))
        if not f100.exists():
            continue
        a, b = np.load(f10), np.load(f100)
        name = f10.stem.replace("_10_", " ")
        sp = list(a["species"])
        n_extra = len(b["p_bar"]) - len(a["p_bar"])
        assert np.allclose(b["p_bar"][n_extra:], a["p_bar"], rtol=1e-10), name
        p = a["p_bar"]
        xa, xb = mix(a, "y"), mix(b, "y")[n_extra:]
        sel = (p >= P_LO) & (p <= P_HI)
        dlog, xmax = {}, {}
        for s in SPECIES:
            i = sp.index(s)
            keep = sel & ((xa[:, i] > X_FLOOR) | (xb[:, i] > X_FLOOR))
            dlog[s] = float(np.max(np.abs(np.log10(xb[keep, i] / xa[keep, i])))) if keep.any() else None
            xmax[s] = float(max(xa[sel, i].max(), xb[sel, i].max()))
        # quench of CH4/CO and NH3 in each model against its own equilibrium column
        q = {}
        for tag, d in (("10", a), ("100", b)):
            x, xe = mix(d, "y"), mix(d, "y_eq")
            pp = d["p_bar"]
            q[f"CH4/CO_{tag}"] = quench_p(
                pp, x[:, sp.index("CH4")] / x[:, sp.index("CO")], xe[:, sp.index("CH4")] / xe[:, sp.index("CO")]
            )
            q[f"NH3_{tag}"] = quench_p(pp, x[:, sp.index("NH3")], xe[:, sp.index("NH3")])
        dd = (b["depth"] - a["depth"]) * 1e6
        wlb, da = binned(a["wl_um"], a["depth"])
        _, db = binned(b["wl_um"], b["depth"])
        ddb = (db - da) * 1e6
        ok = np.isfinite(ddb)
        kmax = int(np.nanargmax(np.abs(ddb)))
        # bottom-layer state of the 10-bar model against the 100-bar model at the same layer
        bot = {s: float(np.log10(xb[0, sp.index(s)] / xa[0, sp.index(s)])) for s in ("CH4", "CO", "NH3", "H2O")}
        rows.append(
            {
                "case": name,
                "certified_10": bool(a["certified"]),
                "certified_100": bool(b["certified"]),
                "stage1_certified_10": bool(a["stage1_certified"]),
                "stage1_certified_100": bool(b["stage1_certified"]),
                "accept_10": int(a["accept_count"]),
                "accept_100": int(b["accept_count"]),
                "solve_s_10": float(a["stage1_s"] + a["stage2_s"]),
                "solve_s_100": float(b["stage1_s"] + b["stage2_s"]),
                "T_10bar_K": float(a["T"][0]),
                "T_100bar_K": float(b["T"][0]),
                "in_window_100bar_grid": bool(b["in_window_100"]),
                "max_dlog10X_1e-4_0.1bar": dlog,
                "max_X_either_1e-4_0.1bar": xmax,
                "max_dlog10X_all": max(v for v in dlog.values() if v is not None),
                "longdy_10": float(a["longdy"]),
                "longdy_100": float(b["longdy"]),
                "dlog10X_10bar_layer_deep_minus_shallow": bot,
                "quench_p_bar_and_bottom_departed": q,
                "native_max_abs_ddepth_ppm": float(np.nanmax(np.abs(dd))),
                "R100_max_abs_ddepth_ppm": float(np.abs(ddb[kmax])),
                "R100_max_at_um": float(wlb[kmax]),
                "R100_rms_ddepth_ppm": float(np.sqrt(np.mean(ddb[ok] ** 2))),
                "R100_mean_ddepth_ppm": float(np.mean(ddb[ok])),
            }
        )
    json.dump(rows, open(HERE / "summary.json", "w"), indent=1)
    print(
        f"{'case':34s} cert10/100 maxdlogX(sp) [X>1e-5]     R100 max ppm (um)  rms   native  T10/T100 K  "
        "q CH4/CO 10|100 bar   q NH3 10|100 bar"
    )
    for r in rows:
        dl = r["max_dlog10X_1e-4_0.1bar"]
        worst = max((s for s in dl if dl[s] is not None), key=lambda s: dl[s])
        big = [s for s in dl if dl[s] is not None and r["max_X_either_1e-4_0.1bar"][s] > 1e-5]
        worst_big = max(big, key=lambda s: dl[s])
        q = r["quench_p_bar_and_bottom_departed"]

        def fq(v):
            return ("none" if v[0] is None else f"{v[0]:.2g}") + ("*" if v[1] else "")

        print(
            f"{r['case']:34s} {int(r['certified_10'])}/{int(r['certified_100'])}     "
            f"{r['max_dlog10X_all']:.2f} ({worst:4s}) [{dl[worst_big]:.2f} {worst_big:4s}]  "
            f"{r['R100_max_abs_ddepth_ppm']:7.2f} ({r['R100_max_at_um']:5.2f})"
            f"  {r['R100_rms_ddepth_ppm']:6.2f} {r['native_max_abs_ddepth_ppm']:7.2f}  "
            f"{r['T_10bar_K']:5.0f}/{r['T_100bar_K']:5.0f}  {fq(q['CH4/CO_10']):>7s}|{fq(q['CH4/CO_100']):<7s}"
            f"      {fq(q['NH3_10']):>7s}|{fq(q['NH3_100']):<7s}"
        )
    print("* the bottom layer itself is off equilibrium by more than", QUENCH_DEX, "dex")


if __name__ == "__main__":
    main()
