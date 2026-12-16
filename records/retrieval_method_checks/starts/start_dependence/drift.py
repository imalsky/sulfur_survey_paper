"""Drift of deep NH3 per continued column: level and rate, and the rate-against-level fit across the columns of a draw.

python scratch/start_dependence/drift.py OUT_TXT GROUP=NPZ,NPZ,... [GROUP=...]
Level: mean log10 X_NH3 over p >= 1 bar. Rate: least-squares slope of that level against model time over the second
half of the saved snapshots (dex/s). The fit over a group's columns gives the level where the rate is zero (the
estimated steady state) and the e-folding time 1/|slope| (ln10 * dex per dex... see the line printed).
"""

import json
import sys

import numpy as np


def level(y, k, i):
    """Return the mean over the layers k of log10 of the mixing ratio of species i."""
    x = y / y.sum(-1, keepdims=True)
    return np.log10(x[..., k, i]).mean(-1)


def main():
    """Print and save the level, rate and fit of deep NH3 for each group of continued columns."""
    out, groups = sys.argv[1], sys.argv[2:]
    lines = []
    for g in groups:
        name, files = g.split("=")
        lv, rt = [], []
        for f in files.split(","):
            d = np.load(f)
            s, p = json.loads(str(d["species"])), d["p_bar"]
            k = p >= 1.0
            t, L = d["t_evo"], level(d["y_evo"], k, s["NH3"])
            h = len(t) // 2
            rate = np.polyfit(t[h:], L[h:], 1)[0]
            l_end = float(level(d["y_final"], k, s["NH3"]))
            lv.append(l_end)
            rt.append(rate)
            lines.append(
                f"{name} {f.split('/')[-1]:24s} deep NH3 start {level(d['y_warm'], k, s['NH3']):.5f} "
                f"end {l_end:.5f} dex at t {float(d['t']):.3e} s; rate (2nd half) {rate:+.3e} dex/s"
            )
        if len(lv) >= 2:
            a, b = np.polyfit(lv, rt, 1)
            lines.append(
                f"{name} fit rate = {a:+.3e} * (level - {-b / a:.3f}) dex/s: zero-rate level {-b / a:.3f}, "
                f"e-folding time {1 / abs(a):.2e} s" + (" (rate rises with level: unstable)" if a > 0 else "")
            )
    print("\n".join(lines))
    open(out, "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
