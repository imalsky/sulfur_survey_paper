"""Rung 1: least-squares refit of production (own orbit, Stage 4 LD) for each visit; check it reproduces emcee."""
import pickle
import sys
import numpy as np
import olib as L

VISITS = [("HAT-P-12b_SOSS", "order1"), ("WASP-107b_SOSS", "order1"), ("WASP-107b_SOSS", "order2"),
          ("WASP-166b_SOSS", "order1"), ("WASP-166b", "nrs1"), ("WASP-107b_G395H", "nrs1"), ("HAT-P-12b", "nrs1")]
sel = sys.argv[1:] or [f"{t}:{d}" for t, d in VISITS]
for key in sel:
    t, d = key.split(":")
    v = L.our_visit(t, d)
    dl, el, _, _ = L.fit_all(v["time"], v["flux"], v["err"], v["mask"], v["orbit"], v["ld"], steps=v["steps"],
                             ramp=v["ramp"], clip=v["clip"])
    v["d_lsq"], v["e_lsq"] = dl, el
    off_e, err_e = L.bar_offset(v["d_emcee"], v["e_ours"], v["d_pub"], v["e_pub"])
    off_l, err_l = L.bar_offset(dl, v["e_ours"], v["d_pub"], v["e_pub"])
    dd = (dl - v["d_emcee"]) * 1e6
    diff = (v["d_emcee"] - v["d_pub"]) * 1e6
    print(f"{t} {d}: n {len(dl)} clip {v['clip']} steps {len(v['steps'])} ramp {v['ramp']} funcs {v['funcs']}")
    print(f"  orbit {v['orbit']}")
    print(f"  table offset {v['offset_table']:+.1f}; emcee recomputed {off_e:+.1f} +- {err_e:.1f}; lsq {off_l:+.1f} +- {err_l:.1f}")
    print(f"  lsq - emcee per bin: mean {dd.mean():+.1f} median {np.median(dd):+.1f} rms {dd.std():.1f} ppm; "
          f"delta {L.delta(dl, v['d_emcee'], v['e_ours'], v['e_pub'])}")
    print(f"  ours-pub per bin: median {np.median(diff):+.1f}, unweighted mean {diff.mean():+.1f}; "
          f"trimmed (drop 5% each end) {np.mean(np.sort(diff)[len(diff)//20: len(diff)-len(diff)//20]):+.1f}", flush=True)
    pickle.dump(v, open(f"base_{t}_{d}.pkl", "wb"))
