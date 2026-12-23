"""Put the final spectra of a survey spec into runs/<NAME>/observations.npz; the run's own go to observations_run.npz.

    python scratch/survey_checks/final_obs.py NAME runs/survey/<case>.yaml      from the repo root
"""
import sys
from pathlib import Path

import numpy as np
from retrieval_framework import observations as O
from retrieval_framework.run_setup import load_spec

run = Path(__file__).resolve().parent / "runs" / sys.argv[1]
cfg = load_spec(sys.argv[2]).cfg
o = O.load_real_observations(cfg)
own = run / "observations_run.npz"
if not own.exists():
    (run / "observations.npz").rename(own)
old = dict(np.load(own))
print({k: v.shape for k, v in old.items()}, {k: np.shape(v) for k, v in o.items()})
new = {k: np.asarray(o[k]) for k in old if k in o}
print("keys not in the new file:", sorted(set(old) - set(new)))
same = len(new["wl"]) == len(old["wl"]) and np.allclose(new["wl_lo"], old["wl_lo"], atol=1e-7) and np.allclose(new["wl_hi"], old["wl_hi"], atol=1e-7)
print(sys.argv[1], "bins", len(old["wl"]), "->", len(new["wl"]), "same edges" if same else "NEW EDGES: spectra must be computed on them")
np.savez(run / "observations.npz", **new)
