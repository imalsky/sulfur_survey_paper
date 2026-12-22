"""Does the least-squares copy reproduce the survey spectra; caches the base fits."""
import pickle
import sys

import numpy as np
from core import CONTROL, FLAGGED, HERE, OTHER, Fit, load, slope_row, survey

keys = FLAGGED + OTHER + CONTROL
for key in keys[int(sys.argv[1]) :: int(sys.argv[2])]:
    v = load(key)
    f = Fit(v)
    d, e = survey(v)
    m = np.isfinite(d)
    r = f.dep[m] - d[m]
    sl = slope_row(v.w[m], e[m])
    print(f"{key[0]:19s}{key[1]:9s} bins {m.sum()}/{len(d)}  ours-survey mean {r.mean():+5.1f} rms {r.std():4.1f} max {np.abs(r).max():5.1f} ppm"
          f" slope {sl @ r:+5.1f} ppm/um; median err {np.median(f.err[m]):.0f} vs {np.median(e[m]):.0f}", flush=True)
    v._c = {}
    pickle.dump(f, open(f"{HERE}/fit_{key[0]}_{key[1]}.pkl", "wb"))
