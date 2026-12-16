"""Collect results/*.json (compare.py) and the orbit files into result.json.

usage: make_result.py
"""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = Path("/scratch/imalsky/soss_pilot")
PRIMARY = {
    "w39b_cm24": "Carter et al. 2024 fixed-LD R100 (ERS data synthesis, Zenodo 10161743): pass-bar reference",
    "w39b_f23": "Feinstein et al. 2023 (NASA archive 5078_1), edges inferred: secondary",
    "w96b_r26": "Radica et al. 2026 exoTEDRF R300 prior-LD slope (Zenodo 17065171): pass-bar reference",
}


def main() -> None:
    """Gather the comparison results, orbits and geometry-test medians into result.json and print one line per case."""
    out = {
        "criterion": "after one weighted constant offset: median |z| < 0.5, fraction |z| > 2 below 0.05, "
        "median error ratio (ours / published) in [0.7, 1.4]; z uses the quadrature sum of errors",
        "eureka": "1.4 as shipped (no survey repairs); jwst 2.0.1; CRDS jwst_1535.pmap",
        "visits": {},
    }
    for f in sorted((HERE / "results").glob("*.json")):
        r = json.loads(f.read_text())
        if "visit" not in r:  # a wavelength-subset bar (subset_bar.py)
            out.setdefault("subsets", {})[f.stem] = r
            continue
        key = f"{r['visit']}_{r['grid']}"
        v = out["visits"].setdefault(r["visit"], {"orbits": {}, "comparisons": {}})
        v["comparisons"].setdefault(key + r["variant"], {"reference": PRIMARY.get(key, ""), "orders": {}})
        v["comparisons"][key + r["variant"]]["orders"][str(r["order"])] = r
    for visit, v in out["visits"].items():
        for o in (1, 2):
            p = DATA / visit / f"orbit_o{o}.json"
            if p.exists():
                orb = json.loads(p.read_text())
                v["orbits"][str(o)] = {k: orb[k] for k in ("t0_bmjd", "a_rs", "inc", "rp", "scatter_mult")}
    from geometry_test import WINDOWS
    import pandas as pd

    for o, windows in WINDOWS.items():
        f = HERE / "results" / f"w96b_geometry_test_o{o}.csv"
        if not f.exists():
            continue
        t = pd.read_csv(f)
        g = out["visits"]["w96b"].setdefault(
            "geometry_test",
            {
                "note": "channel subset refit with Radica et al. 2026 T0, a/R*, i fixed (1000 steps, 300 burn); "
                "medians of depth differences in ppm, before the constant offset"
            },
        )
        g[f"order_{o}"] = {
            f"{lo}-{hi}um": {
                "n": int(len(w)),
                **{
                    c: round(float(w[c].median()), 1)
                    for c in ("pubgeom_minus_main", "main_minus_pub", "pubgeom_minus_pub")
                },
            }
            for lo, hi in windows
            for w in [t[(t.wave >= lo) & (t.wave < hi)]]
        }
    (HERE / "result.json").write_text(json.dumps(out, indent=1))
    for visit, v in out["visits"].items():
        for key, c in v["comparisons"].items():
            for o, r in c["orders"].items():
                print(
                    f"{key} order {o}: n={r['n_bins']} offset={r['offset_ppm']:+.0f} ppm med|z|={r['median_abs_z']:.2f}"
                    f" f2={r['fraction_beyond_2sigma']:.3f} ratio={r['median_error_ratio_ours_over_published']:.2f}"
                    f" slope={r['slope_ppm_per_um']:+.0f}+-{r['slope_err_ppm_per_um']:.0f} ppm/um"
                    f" pass={r['pass']}"
                )


if __name__ == "__main__":
    main()
