"""The mass-in-the-RT response at two reference rows, chemistry frozen: size, shape and band means at +-1 sigma.

Usage: compare_rt.py OBS_NPZ CONFIG_JSON LNM_SIGMA OUT_DIR_A OUT_DIR_B [...]

Each OUT_DIR holds rt_000.npz (fd_rt.py). Prints, per row: the chi-square change of a +1 sigma mass with all else
fixed and with the offsets refitted, the CO2 and SO2 band-mean shifts in ppm and in band sigma; and the cosine
between the rows' whitened responses (offsets projected out).
"""

import json
import sys
from pathlib import Path

import numpy as np

CO2_BAND, SO2_BAND = (4.20, 4.45), (3.95, 4.15)
PPM = 1e-6


def main():
    """Print the RT-response comparison of the given rows (see the module docstring)."""
    with np.load(sys.argv[1]) as z:
        sigma, wl, group = z["sigma"], z["wl"], z["group"]
    cfgj = json.loads(Path(sys.argv[2]).read_text())
    sig_m = float(sys.argv[3])
    offs = [g for g in cfgj["instrument_groups"] if g != cfgj["offset_reference"]]
    Ow = np.stack([(group == g).astype(float) for g in offs], axis=1) / sigma[:, None]
    proj = np.eye(len(sigma)) - Ow @ np.linalg.pinv(Ow)
    vecs = {}
    for d in sys.argv[4:]:
        rt = np.load(Path(d) / "rt_000.npz")
        P, D, mu = [str(p) for p in rt["params"]], rt["deltas"], rt["mu"]
        r = {}
        for s in (+1, -1):
            i = [k for k in range(len(P)) if P[k] == "lnM_rt" and np.isclose(D[k], s * sig_m)][0]
            dm = mu[i] - rt["mu0"]
            w = dm / sigma
            r[s] = dm
            line = (
                f"{Path(d).name} {s:+d} sigma: dchi2 all fixed {w @ w:.2f}, offsets refit {(proj @ w) @ (proj @ w):.2f}"
            )
            for bn, (a, b) in (("CO2", CO2_BAND), ("SO2", SO2_BAND)):
                m = (wl >= a) & (wl <= b)
                bs = np.sqrt(np.sum(sigma[m] ** 2)) / m.sum()
                line += f"; {bn} {dm[m].mean() / PPM:+.1f} ppm ({dm[m].mean() / bs:+.2f} band sigma, {m.sum()} bins)"
            print(line)
        vecs[Path(d).name] = proj @ (r[+1] / sigma)
    names = list(vecs)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = vecs[names[i]], vecs[names[j]]
            print(
                f"cosine of the offset-projected whitened +1 sigma responses, {names[i]} vs {names[j]}: "
                f"{a @ b / np.linalg.norm(a) / np.linalg.norm(b):.4f}; "
                f"norm ratio {np.linalg.norm(a) / np.linalg.norm(b):.3f}"
            )


if __name__ == "__main__":
    main()
