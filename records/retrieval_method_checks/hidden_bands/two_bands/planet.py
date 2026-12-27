"""Another survey planet for emulate.py, on the survey's spectrum as it stands.  python planet.py PLANET PROCESSES {start|setup|IN.npy} OUT  (petitRADTRANS python)

start: a least-squares fit with CS2, written to start_PLANET.json. setup and IN.npy: as in spectra.py, with PLANET in place of the cloud's name.
"""

import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = Path("/home/imalsky/VULCAN_Project")
PLANET, PROCESSES, IN, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
X = ROOT / "sulfur_survey_paper/records/retrieval_method_checks/extra_gases"
FIRST = {"wasp80b": {"t": 450.0, "CH4": -4.2, "log_so2": -9.0, "H2O": -2.0, "CO": -2.5, "CO2": -4.5},
         "hatp12b": {"t": 510.0, "CH4": -6.7, "log_so2": -6.5, "H2O": -2.0, "CO": -2.5, "CO2": -4.0},
         "hd209458b": {"t": 930.0, "CH4": -6.0, "log_so2": -5.5, "H2O": -3.0, "CO": -3.0, "CO2": -5.5},
         "wasp39b": {"t": 700.0, "CH4": -8.0, "log_so2": -5.0, "H2O": -2.0, "CO": -2.0, "CO2": -4.0}}  # fmt: skip
begin = HERE / f"start_{PLANET}.json"
first = HERE / f"first_{PLANET}.json"
if not begin.is_file():
    first.write_text(
        json.dumps(
            json.loads((X / "start_wasp107b.json").read_text())
            | {"ln_r": 0.0, "NH3": -9.0, "HCN": -9.0, "H2S": -4.0}
            | FIRST[PLANET]
        )
    )
sys.path.insert(0, str(X))
sys.argv = [
    "band_shapes.py",
    str(ROOT / f"vulcan-retrieval/output/survey/{PLANET}_all_nautilus"),
    str(begin if begin.is_file() else first),
    str(HERE / "zero_counts.csv"),
    "1",
]
import band_shapes as B

FIT = B.Fit({"free": {"CS2": -5.5}, "start": {}})
NAMES = list(FIT.free)


def depth(x):
    d = FIT.depth(dict(zip(NAMES, map(float, x))))
    return np.full(B.Y.size, np.nan) if d is None else d


def best(job):
    return B.Fit(job).run()


if __name__ == "__main__":
    if IN == "start":
        jobs = [{"free": {"CS2": c}, "start": {"log_mie": m}} for c in (-5.0, -9.0) for m in (-4.7, -9.0)]
        with Pool(PROCESSES) as pool:
            r = pool.map(best, jobs, chunksize=1)
        for q in r:
            print(PLANET, "chi2", round(q[0], 1), q[1], q[2], flush=True)
        p = min(r, key=lambda q: q[0])[2]
        begin.write_text(json.dumps({k: p[k] for k in NAMES}))
    elif IN == "setup":
        cfg = B.CASE.config
        np.savez(OUT, names=NAMES, lo=FIT.lo, hi=FIT.hi, start=[FIT.free[k] for k in NAMES], y=B.Y, cov=FIT.errors, group=B.GROUP, nuisance=FIT.nuisance,
                 mass_sigma=cfg["prior_lnM_sigma"], level=(cfg["rp_cm"] / cfg["rstar_cm"]) ** 2, **{k: B.O[k] for k in ("wl", "wl_lo", "wl_hi")})  # fmt: skip
    else:
        x = np.load(IN)
        with Pool(PROCESSES) as pool:
            d = np.array(pool.map(depth, x, chunksize=4))
        np.savez(OUT, x=x, d=d)
        print(f"{OUT}: {len(x)} spectra, {np.isnan(d[:, 0]).sum()} without an answer", flush=True)
