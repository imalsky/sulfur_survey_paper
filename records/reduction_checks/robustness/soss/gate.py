"""Gate: least-squares refit of production (sci grid, production orbit/LD/clips) against the shipped emcee spectrum.
usage: gate.py TARGET ORDER  -> prints and writes gate_<target>_<order>.pkl
"""
import pickle
import sys
import time

import numpy as np

import rb

t, o = sys.argv[1:3]
v = rb.load(t, o)
t0 = time.time()
r = rb.arrays(rb.fit_all(v), len(v["flux"]))
dep_prod = v["rp_prod"] ** 2
e_prod = 2 * v["rp_prod"] * 0.5 * (v["rp_elo"] + v["rp_ehi"])
diff = (r["depth"] - dep_prod) * rb.PPM
w = 1 / e_prod**2
print(f"{t} {o}: nbin {len(diff)} nint {v['time'].size} clip {v['clip']} events {v['events']} steps {len(v['steps_t'])} "
      f"ramp {v['ramp']}  [{time.time()-t0:.0f}s]")
print(f"  lsq-emcee depth (ppm): mean {diff.mean():+.2f} wmean {np.sum(w*diff)/np.sum(w)*1:+.2f} median {np.median(diff):+.2f} "
      f"rms {diff.std():.2f}; max|{np.abs(diff).max():.1f}|; in prod-error units rms {np.sqrt(np.mean((diff*1e0/ (e_prod*rb.PPM))**2)):.3f}")
print(f"  error ratio lsq/emcee: median {np.median(r['err']/e_prod):.3f} min {np.min(r['err']/e_prod):.3f} max {np.max(r['err']/e_prod):.3f}")
print(f"  scatter mult s: median {np.median(r['s']):.2f}; production white {v['orbit_json']['scatter_mult']:.2f}")
v["base"] = r
pickle.dump(v, open(f"{rb.OUT}/gate_{t}_{o}.pkl", "wb"))
