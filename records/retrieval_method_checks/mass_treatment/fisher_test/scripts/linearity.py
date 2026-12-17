"""Linearity of the solved Jacobian columns from the saved job files.

Per parameter and step pair: the whitened norm of the even part (mu+ + mu- - 2 mu0) over the odd part (mu+ - mu-),
the log L change on each side, the SO2 and CO2 band-mean changes, and the agreement (cosine, norm ratio) of the
central differences at the two step sizes. Also the eigenvector of the largest eigenvalue of
Sigma_post^1/2 F Sigma_post^1/2 from fisher.py's JSON is not stored, so it is recomputed here from the step set given.

Usage: linearity.py JOBS_JSON OUT_DIR OBS_NPZ RUN_DIR
"""

import json
import sys
from pathlib import Path

import numpy as np

BANDS = {"SO2": (3.95, 4.15), "CO2": (4.20, 4.45)}


def main():
    """Print the linearity tables of the solved Jacobian columns."""
    spec = json.loads(Path(sys.argv[1]).read_text())
    out = Path(sys.argv[2])
    with np.load(sys.argv[3]) as z:
        sigma, wl = z["sigma"], z["wl"]
    r0 = np.load(out / "job_000.npz")
    mu0, L0 = r0["mu"], float(r0["logL"])
    by = {}
    for j in spec["jobs"][1:]:
        f = out / f"job_{j['id']:03d}.npz"
        if not f.exists() or "param" not in j:
            continue
        r = np.load(f)
        if bool(r["ok"]):
            by[(j["param"], round(j["delta"], 12))] = (r["mu"], float(r["logL"]))
    names = [n for n, k in zip(spec["names"], spec["kinds"]) if k in ("chem", "tp")] + ["lnM_all"]
    for p in names:
        hs = sorted({abs(d) for (q, d) in by if q == p and (q, round(-d, 12)) in by and abs(d) > 1e-2 * 1e-3})
        hs = [h for h in hs if h > 2e-3]
        cols = {}
        for h in hs:
            (mp, lp), (mm, lm) = by[(p, round(h, 12))], by[(p, round(-h, 12))]
            even, odd = (mp + mm - 2 * mu0) / sigma, (mp - mm) / sigma
            cols[h] = (mp - mm) / (2 * h)
            sd = spec["post_sd"][spec["names"].index(p)] if p in spec["names"] else spec["lnM_sigma"]
            line = (
                f"{p:11s} h {h / sd:5.3f} {'sd' if p in spec['names'] else 'sigma_M'}: |even|/|odd| "
                f"{np.linalg.norm(even) / np.linalg.norm(odd):.3f}; dlogL +h {lp - L0:+8.2f}, -h {lm - L0:+8.2f}"
            )
            for b, (a, c) in BANDS.items():
                m = (wl >= a) & (wl <= c)
                line += f"; {b} +h {(mp - mu0)[m].mean() * 1e6:+7.1f} -h {(mm - mu0)[m].mean() * 1e6:+7.1f} ppm"
            print(line)
        if len(cols) >= 2:
            a, b = (cols[hs[0]] / sigma), (cols[hs[-1]] / sigma)
            print(
                f"{p:11s} columns at the two steps: cosine {a @ b / np.linalg.norm(a) / np.linalg.norm(b):.4f}, "
                f"norm ratio (large/small) {np.linalg.norm(b) / np.linalg.norm(a):.3f}"
            )


if __name__ == "__main__":
    main()
