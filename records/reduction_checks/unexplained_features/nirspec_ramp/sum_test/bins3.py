"""Depth change that the box loss implies in each bin of the fits, both detectors. python bins3.py (Eureka! python, from the survey folder)."""

import sys
import types
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "row_test"))
VR = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval")
CASES = {"hatp1b": ("HAT-P-1b", "HAT-P-1b_nrs1", 1), "wasp39b": ("WASP-39b", "WASP-39b_nrs1", 4), "wasp107b": ("WASP-107b_G395H", "WASP-107b_G395H_nrs1", 1)}
HOT = {"hatp1b": (150, 151, 993, 1509), "wasp107b": (621, 929)}
SMOOTH = ((1, 4), (3, 3), (3, 5))  # first pairs left out (times 4 on 69 pairs), degree


def depths():
    """Bins of both detectors. WASP-39b's NRS2 ramps are not saved: it gets the mean of the other two, by wavelength."""
    import h5py
    from implied import SETS, nbr, response

    for v in ("WASP-107b_G395H", "HAT-P-1b"):
        SETS[f"{v}_nrs2"] = (Path(f"/scratch/imalsky/unknowns/nir/{v}_nrs2.npz"), v)
    for case, (visit, first, times) in CASES.items():
        for det in ("nrs1", "nrs2"):
            tag = first.replace("nrs1", det)
            if tag not in SETS:
                continue
            path = SETS[tag][0]
            q = np.load(path)
            obs = np.load(VR / f"output/survey/{'hatp1b' if det == 'nrs2' else case}_all_nautilus/observations.npz")  # WASP-107b's fit has no NRS2 bins
            use = obs["group"].astype(str) == det.upper()
            f3 = sorted(Path(f"data/inhouse_reductions/{visit}/{det}").glob("Stage3/*/*/S3_*_SpecData.h5"))[-1]
            with h5py.File(f3) as h:
                wave, x = h["wave_1d"][:], h["x"][:].astype(int)
            real = np.load
            np.load = lambda p, *a, _r=real, _q=path, _t=tag, **k: _r(_q if str(p).endswith(f"{_t}.npz") else p, *a, **k)
            sh = nbr.setup(tag)[3]
            np.load = real
            col = q["lin"][sh < 1e-6].astype(float).mean(0)
            res = np.full((len(SMOOTH), 1, use.sum()), np.nan)
            for i, (lo, hi) in enumerate(zip(obs["wl_lo"][use], obs["wl_hi"][use], strict=True)):
                s = x[(wave >= lo) & (wave < hi)]
                s = s[q["good"][s] & np.logical_not(np.isin(s, HOT.get(case, ()) if det == "nrs1" else ()))]
                f = col[:, s].sum(1)
                for k, (skip, deg) in enumerate(SMOOTH):
                    res[k, 0, i] = -response(f, skip * times, deg)[2]
            np.savez(HERE / f"bins_{case}_{det}.npz", change=res, wl=obs["wl"][use])
            print(case, det)
            for k, s in enumerate(SMOOTH):
                print(f"   {s} ", " ".join(f"{v:+.2f}" for v in res[k, 0]))


if __name__ == "__main__":
    depths()
