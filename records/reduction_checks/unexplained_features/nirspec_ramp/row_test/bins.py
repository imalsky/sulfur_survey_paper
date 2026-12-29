"""Depth change that cause B implies in each NRS1 bin of the fit, and what it does to S/C on the saved final fits.

python bins.py depths        Eureka! python: writes bins_<case>.npz
python bins.py fits OUT      the retrieval's python on CPU, from the vulcan-retrieval root: reweights the final fits
"""

import sys
import types
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[4]
VR = PAPER.parent / "vulcan-retrieval"
TESTS = PAPER / "records/retrieval_method_checks/final_fit_repeats/tests.py"
CASES = {"hatp1b": ("HAT-P-1b", "HAT-P-1b_nrs1", 1), "wasp39b": ("WASP-39b", "WASP-39b_nrs1", 4)}
HOT = {"hatp1b": (993, 1509)}  # columns whose own ramp is over 3 % off their neighbours'
SMOOTH = ((1, 4), (3, 3), (3, 5))  # first pairs left out (times 4 on 69 pairs), degree


def depths():
    import h5py
    from implied import SETS, nbr, response

    for case, (visit, tag, times) in CASES.items():
        path = SETS[tag][0]
        q = np.load(path)
        obs = np.load(VR / f"output/survey/{case}_all_nautilus/observations.npz")
        use = obs["group"].astype(str) == "NRS1"
        f3 = sorted(Path(f"data/inhouse_reductions/{visit}/nrs1").glob("Stage3/*/*/S3_*_SpecData.h5"))[-1]
        with h5py.File(f3) as h:
            wave, x = h["wave_1d"][:], h["x"][:].astype(int)
        real = np.load
        np.load = lambda p, *a, _r=real, _q=path, _t=tag, **k: _r(_q if str(p).endswith(f"{_t}.npz") else p, *a, **k)
        sh = nbr.setup(tag)[3]
        np.load = real
        col = q["lin"][sh < 1e-6].astype(float).mean(0)
        g = len(col)
        res = np.full((len(SMOOTH), 2, use.sum()), np.nan)
        for i, (lo, hi) in enumerate(zip(obs["wl_lo"][use], obs["wl_hi"][use], strict=True)):
            s = x[(wave >= lo) & (wave < hi)]
            s = s[q["good"][s] & np.logical_not(np.isin(s, HOT.get(case, ())))]
            f = col[:, s].sum(1)
            for k, (skip, deg) in enumerate(SMOOTH):
                n = skip * times
                res[k, 0, i] = -response(f, n, deg)[2]
                c = np.polynomial.Chebyshev.fit(np.arange(g)[n:], f[n:], deg)
                res[k, 1, i] = res[k, 0, i] + (f[:n] - c(np.arange(n))).sum() / f.sum() * 100  # counts of the first pairs that do not follow the star
        np.savez(HERE / f"bins_{case}.npz", change=res, wl=obs["wl"][use])
        print(case, "bins", use.sum())
        for k, s in enumerate(SMOOTH):
            for j, t in enumerate(("B", "B and first pairs")):
                print(f"   {s} {t:18s}", " ".join(f"{v:+.2f}" for v in res[k, j]))


def fits():
    sys.argv = ["tests.py", sys.argv[2]]
    src = TESTS.read_text().split("\nOUT.mkdir(")[0]  # without its own run
    T = types.ModuleType("tests")
    T.__file__ = str(TESTS)
    exec(compile(src, T.__file__, "exec"), T.__dict__)

    for case in CASES:
        f, change = T.fit(case), np.load(HERE / f"bins_{case}.npz")["change"]
        use = f.group == "NRS1"
        for k, s in enumerate(SMOOTH):
            for j, t in enumerate(("B", "B+first pairs")):
                c = change[k, j] / 100 * f.obs["depth"][use]
                c = c - np.average(c, weights=f.obs["sigma"][use] ** -2)
                d = f.obs["depth"].copy()
                d[use] += c
                print(f"   change {1e6 * c.min():+.0f} to {1e6 * c.max():+.0f} ppm, rms {1e6 * c.std():.0f}")
                f.record("rowB", f"{t} {s}", 1.0, f.weigh(f.log_l(depth=d)))


{"depths": depths, "fits": fits}[sys.argv[1]]()
