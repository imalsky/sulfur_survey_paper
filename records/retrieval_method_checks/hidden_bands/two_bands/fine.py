"""True spectra of the sampled points on the published MIRI spectra's own finer bins.  python fine.py PROCESSES OUT.npz  (petitRADTRANS python)

Bins: our near-infrared ones, then those of the two published grids (edges half way between the centres).
"""

import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N, OUT = int(sys.argv[1]), sys.argv[2]
sys.path.insert(0, str(HERE.parent))
sys.argv = ["hide.py", "1", "unused"]
import hide as H

FIT = H.B.Fit({"free": {"CS2": -5.6}, "miri_noise": H.NOISE})
NAMES = list(FIT.free)
near = H.G != "MIRI"
lo, hi, group = [H.O["wl_lo"][near]], [H.O["wl_hi"][near]], [H.G[near]]
for t in ("5453_1", "5285_1"):
    wl = H.table(t)[0]
    wl = np.sort(wl[(wl > 5) & (wl < 10)])
    mid = (wl[1:] + wl[:-1]) / 2
    (
        lo.append(np.r_[2 * wl[0] - mid[0], mid]),
        hi.append(np.r_[mid, 2 * wl[-1] - mid[-1]]),
        group.append(np.full(wl.size, t)),
    )
lo, hi, group = map(np.concatenate, (lo, hi, group))
H.B.MODEL.bin_weights = H.B.atmosphere._bin_weights(H.B.WL, lo, hi)


def depth(x):
    d = FIT.depth(dict(zip(NAMES, map(float, x))))
    return np.full(lo.size, np.nan) if d is None else d


if __name__ == "__main__":
    x = np.concatenate([np.load(HERE / f"spectra_mie_{r}.npz")["x"] for r in (5, 4, 3)])
    with Pool(N) as pool:
        d = np.array(pool.map(depth, x, chunksize=8))
    np.savez(HERE / OUT, x=x, d=d, wl_lo=lo, wl_hi=hi, group=group)
    print("FINE DONE", len(x), np.isnan(d[:, 0]).sum(), flush=True)
