"""Trajectories of the continued columns: deep NH3, HCN, CH4 (column mean of log10 X over p >= 1 bar) and element drift.

python scratch/start_dependence/traj.py OUT_TXT NPZ [NPZ ...]
For each npz: the start (warm column), every saved snapshot and the final column, with model time.
For pairs (same task, routes s2 and cold, same prefix) also the s2 - cold gap at the final time.
"""

import json
import sys

import numpy as np

SP = ("NH3", "HCN", "CH4", "N2", "CO", "SO2")


def deep_mean(y, sidx, p):
    """Return the mean log10 mixing ratio of each tracked species for p >= 1 bar and for 1e-4 to 1e-2 bar."""
    x = y / y.sum(-1, keepdims=True)
    k = p >= 1.0
    return {s: float(np.log10(x[k, sidx[s]]).mean()) for s in SP}, {
        s: float(np.log10(x[(p > 1e-4) & (p < 1e-2), sidx[s]]).mean()) for s in SP
    }


def main():
    """Print and save the trajectories of each continued column, and the s2 - cold gaps of matching pairs."""
    out_txt, files = sys.argv[1], sys.argv[2:]
    lines = []
    finals = {}
    for f in files:
        d = np.load(f)
        sidx, p = json.loads(str(d["species"])), d["p_bar"]
        t = json.loads(str(d["task"]))
        tag = f.split("/")[-1].removesuffix(".npz")
        lines.append(
            f"{tag}: {t['col']} lnZ {t['lnZ']:+.2f} route {d['route']}; "
            f"exit accept {int(d['accept'])} t {float(d['t']):.3e} s "
            f"dt {float(d['dt']):.2e} longdy {float(d['longdy']):.3g} "
            f"cert-at-exit {bool(d['cert'])} reason {int(d['reason'])} "
            f"wall {float(d['wall_s']):.0f} s; elem final {np.array2string(d['elem_final'], precision=6)}"
        )
        snaps = [("start", 0.0, d["y_warm"])] + [
            (f"step {250 * (j + 1)}", d["t_evo"][j], d["y_evo"][j]) for j in range(len(d["t_evo"]))
        ]
        snaps.append(("final", float(d["t"]), d["y_final"]))
        show = [0, 1, 2, 4, 8, 16, 32, 48, 64, len(snaps) - 1]
        for j in sorted(set(i for i in show if i < len(snaps))):
            name, tt, y = snaps[j]
            dm, um = deep_mean(y, sidx, p)
            lines.append(
                f"   {name:11s} t {tt:9.2e}  deep "
                + " ".join(f"{s} {dm[s]:6.2f}" for s in SP)
                + "  | 1e-4..1e-2 bar NH3 "
                + f"{um['NH3']:6.2f} HCN {um['HCN']:6.2f}"
            )
        finals.setdefault(t["col"] + json.dumps(t), {})[str(d["route"])] = (d["y_final"], d["y_warm"], sidx, p)
    for key, r in finals.items():
        if "s2" in r and "cold" in r:
            (ya, wa, sidx, p), (yb, wb, _, _) = r["s2"], r["cold"]
            mix = lambda y: y / y.sum(1, keepdims=True)  # noqa: E731
            k = p >= 1.0
            g0 = {s: np.abs(np.log10(mix(wa)[k, sidx[s]] / mix(wb)[k, sidx[s]])).max() for s in SP}
            g1 = {s: np.abs(np.log10(mix(ya)[k, sidx[s]] / mix(yb)[k, sidx[s]])).max() for s in SP}
            gall = np.nanmax(
                np.abs(np.log10(np.maximum(mix(ya), 1e-30) / np.maximum(mix(yb), 1e-30)))[
                    (mix(ya) > 1e-12) & (mix(yb) > 1e-12)
                ]
            )
            lines.append(
                f"{key[:14]} deep max gap s2 vs cold, start -> final: "
                + " ".join(f"{s} {g0[s]:.3f}->{g1[s]:.3f}" for s in SP)
                + f"; all cells X>1e-12 final {gall:.3f} dex"
            )
    print("\n".join(lines))
    open(out_txt, "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
