"""Put the final spectra of a survey spec into runs/<NAME>/observations.npz, on the run's own bins; the run's own spectra go to
observations_run.npz. A bin of the run that the spec leaves out gets an infinite error.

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
at = [np.flatnonzero((old["group"] == g) & (np.abs(old["wl_lo"] - a) < 1e-7) & (np.abs(old["wl_hi"] - b) < 1e-7)) for g, a, b in zip(new["group"], new["wl_lo"], new["wl_hi"])]
same = all(len(i) == 1 for i in at)
print(sys.argv[1], "bins", len(old["wl"]), "->", len(new["wl"]), "on the run's bins" if same else "NEW EDGES: spectra must be computed on them")
if same:
    i, full = np.concatenate(at), {k: v.copy() for k, v in old.items()}
    full["sigma"][:] = np.inf
    for k in new:
        if np.ndim(new[k]):
            full[k][i] = new[k]
    print("left out:", " ".join(f"{a:.4f}-{b:.4f}" for a, b in zip(old["wl_lo"][np.isinf(full["sigma"])], old["wl_hi"][np.isinf(full["sigma"])])) or "none")
    new = full
np.savez(run / "observations.npz", **new)
