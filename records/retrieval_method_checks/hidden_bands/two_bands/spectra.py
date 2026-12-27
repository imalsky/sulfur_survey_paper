"""Compute the model's spectra for a table of parameters.  python spectra.py CLOUD PROCESSES IN.npy OUT.npz  (petitRADTRANS python)

With IN = "setup" it writes setup_CLOUD.npz: names, ranges, data, errors, bins and offsets. The set-up is hide.py's.
"""

import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

CLOUD_NAME, PROCESSES, IN, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.argv = ["hide.py", "1", "unused"]
import hide as H

c = H.CLOUD[CLOUD_NAME]
FIT = H.B.Fit(
    {
        "free": c.get("free", {}) | {"CS2": -5.6},
        "start": c.get("start", {}),
        "fixed": c.get("fixed", {}),
        "miri_noise": H.NOISE,
    }
)
NAMES = list(FIT.free)


def depth(x):
    d = FIT.depth(dict(zip(NAMES, map(float, x))) | c.get("fixed", {}))
    return np.full(H.B.Y.size, np.nan) if d is None else d


if __name__ == "__main__":
    if IN == "setup":
        start = [c.get("start", {}).get(k, v) for k, v in FIT.free.items()]
        cfg = H.B.CASE.config
        np.savez(OUT, names=NAMES, lo=FIT.lo, hi=FIT.hi, start=start, y=H.B.Y, cov=FIT.errors, group=H.G, nuisance=FIT.nuisance,
                 mass_sigma=cfg["prior_lnM_sigma"], level=(cfg["rp_cm"] / cfg["rstar_cm"]) ** 2, **{k: H.O[k] for k in ("wl", "wl_lo", "wl_hi")})  # fmt: skip
    else:
        x = np.load(IN)
        with Pool(PROCESSES) as pool:
            d = np.array(pool.map(depth, x, chunksize=4))
        np.savez(OUT, x=x, d=d)
        print(f"{OUT}: {len(x)} spectra, {np.isnan(d[:, 0]).sum()} without an answer", flush=True)
