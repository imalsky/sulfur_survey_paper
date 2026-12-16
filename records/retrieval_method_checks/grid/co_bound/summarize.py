"""Tabulate the stage-1 b_z bounds from res/*.json (python scratch/co_bound/summarize.py)."""

import glob
import json
import math
from pathlib import Path

import numpy as np

RES = Path(__file__).parent / "res"
CO_BASE = 0.54935
EDGES = (0.0, 0.1, 0.15, 0.2, 0.24)
PLANETS = ("toi1130b", "wasp107b", "wasp39b", "hd209458b", "wasp17b", "tres4b")


def co_max(b):
    """Return the largest C/O allowed by the bound b (a log offset from the baseline C/O)."""
    return CO_BASE * math.exp(b)


def main():
    """Print the bound tables of every planet and the summary of the random prior draws."""
    allmin = []
    rand_rows = []
    for pl in PLANETS:
        rows, head = [], None
        for f in sorted(glob.glob(str(RES / f"{pl}_p*.json"))):
            d = json.load(open(f))
            head = d
            rows += d["rows"]
        rr = []
        for f in sorted(glob.glob(str(RES / f"{pl}_rand*.json"))):
            rr += json.load(open(f))["rows"]
        rand_rows += [(pl, r) for r in rr]
        if head is None:
            continue
        print(
            f"\n## {pl}  ({head['vulcan_cfg']}; build-column bound {head['build_column_bound']:+.3f}; "
            f"C/O engine {head['baseline_c_to_o_engine']:.5f} provenance {head['baseline_c_to_o_provenance']:.5f}; "
            f"eq screen min {head['screen_eq_bound_min_over_s_o']:+.3f})"
        )
        print(
            "label | Tirr logk logg Tint | lnKzz | T1bar | T1mbar | cert acc | bound conv | min s_o | photosph | "
            "p_bind | CO2 CH4 share | eq bound | C/O_max | engine ceiling min"
        )
        for r in rows:
            c = r["converged"] or {}
            ce = r.get("ceilings_engine_test") or {}
            cemin = min((v for v in ce.values() if v is not None), default=float("nan"))
            b = c.get("bound_min_over_s_o", float("nan"))
            allmin.append((b, pl, r["label"], r["certified"]))
            tp = r["tp"]
            print(
                f"{r['label']} | {tp[0]:.0f} {tp[1]:+.2f} {tp[2]:+.2f} {tp[3]:.0f} | {r['lnKzz']:+.2f} | "
                f"{r['T_1bar']:.0f} | {r['T_1mbar']:.0f} | {int(r['certified'])} {r['accept_count']} | "
                f"{c.get('bound', float('nan')):+.3f} | {b:+.3f} | {c.get('bound_photosphere', float('nan')):+.3f} | "
                f"{c.get('p_bind_bar', float('nan')):.1e} | {c.get('co2_share_bind', float('nan')):.2f} "
                f"{c.get('ch4_share_bind', float('nan')):.2f} | {r['equilibrium']['bound_min_over_s_o']:+.3f} | "
                f"{co_max(b):.3f} | {cemin:+.3f}"
            )
    allmin.sort()
    print(
        "\nlowest designed draws (bound min over s_o):", [(round(b, 3), p, lab, cert) for b, p, lab, cert in allmin[:8]]
    )
    certmin = [x for x in allmin if x[3]]
    print("lowest certified designed draws:", [(round(b, 3), p, lab) for b, p, lab, _ in certmin[:5]])
    if rand_rows:
        print(f"\n## random prior draws: {len(rand_rows)}")
        for pl in PLANETS:
            bs = np.array([(r["converged"] or {}).get("bound_min_over_s_o", np.nan) for p, r in rand_rows if p == pl])
            ph = np.array([(r["converged"] or {}).get("bound_photosphere", np.nan) for p, r in rand_rows if p == pl])
            if not len(bs):
                continue
            frac = {e: float(np.mean(bs < e)) for e in EDGES}
            print(
                f"{pl}: n={len(bs)} min {np.nanmin(bs):+.3f} median {np.nanmedian(bs):+.3f} "
                f"photosphere-only min {np.nanmin(ph):+.3f}; fraction with bound below edge "
                + " ".join(f"{e:.2f}:{v:.2f}" for e, v in frac.items())
            )
        bs = np.array([(r["converged"] or {}).get("bound_min_over_s_o", np.nan) for _, r in rand_rows])
        kz = np.array([r["lnKzz"] for _, r in rand_rows])
        print(
            "all: min %+.3f; fraction below 0.24: %.2f; below 0.10: %.2f"
            % (np.nanmin(bs), np.mean(bs < 0.24), np.mean(bs < 0.10))
        )
        for lo, hi in ((-5, -2), (-2, 1), (1, 4), (4, 10)):
            m = (kz >= lo) & (kz < hi)
            if m.any():
                print(
                    f"  lnKzz [{lo},{hi}): n={m.sum()} min {np.nanmin(bs[m]):+.3f} "
                    f"frac<0.24 {np.mean(bs[m] < 0.24):.2f}"
                )
        cert = np.array([r["certified"] for _, r in rand_rows])
        ph = np.array([(r["converged"] or {}).get("bound_photosphere", np.nan) for _, r in rand_rows])
        print(
            f"certified only: n={cert.sum()} min {np.nanmin(bs[cert]):+.3f}; "
            + " ".join(f"frac<{e}: {np.mean(bs[cert] < e):.3f}" for e in (0.1, 0.24, 0.3, 0.4, 0.5))
        )
        print(
            f"photosphere (1e-4 - 1 bar) only, certified: min {np.nanmin(ph[cert]):+.3f}; all: min {np.nanmin(ph):+.3f}"
        )
        worst = sorted(
            (
                (r["converged"] or {}).get("bound_min_over_s_o", np.nan),
                p,
                r["label"],
                round(r["lnKzz"], 2),
                round(r["T_1bar"]),
                r["certified"],
            )
            for p, r in rand_rows
        )[:8]
        print("worst random:", worst)


if __name__ == "__main__":
    main()
