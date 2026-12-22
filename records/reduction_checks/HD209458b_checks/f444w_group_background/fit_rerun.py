"""HD 209458b F444W: least-squares depths of rerun Stage 4 (pub grid) light curves with our recipe (production orbit,
held MPS-ATLAS coefficients, clip, linear baseline), against the same fit of a baseline Stage 4 and of Xue's pinned
reference. Prints per label: offset vs Xue (pass-bar weighting), change vs baseline (weighted mean, error = weighted
scatter / sqrt n), median error ratio rerun/baseline and the implied ours/Xue error ratio.
usage: fit_rerun.py BASE_LCDATA LABEL=LCDATA [LABEL=LCDATA ...]
"""
import sys

import h5py
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L  # noqa: E402


def load(path, v):
    with h5py.File(path) as h:
        lo = h["wave_low"][()].astype(float)
        hi = h["wave_hi"][()].astype(float)
        idx = [int(np.argmin(np.abs(lo - a))) for a in v["lo"]]
        if not np.allclose(lo[idx], v["lo"]) or not np.allclose(hi[idx], v["hi"]):
            raise ValueError(f"{path}: bins differ")
        return (h["time"][()].astype(float), h["data"][()].astype(float)[idx], h["err"][()].astype(float)[idx],
                h["mask"][()].astype(bool)[idx])


def fit(v, lc):
    t, f, e, m = lc
    d, de, _, _ = L.fit_all(t, f, e, m, v["orbit"], v["ld"], steps=v["steps"], ramp=v["ramp"], clip=v["clip"])
    return d, de


def main():
    v = L.our_visit("HD209458b_F444W", "nrcalong")
    prod = fit(v, (v["time"], v["flux"], v["err"], v["mask"]))
    base = fit(v, load(sys.argv[1], v))
    eo, ep = v["e_ours"], v["e_pub"]
    ratio0 = np.median(eo / ep)
    print(f"production emcee offset vs Xue pinned {v['offset_table']}; median error ratio ours/Xue (emcee) {ratio0:.3f}")
    for name, (d, de) in (("production LCData", prod), ("baseline", base)):
        o, oe = L.bar_offset(d, eo, v["d_pub"], ep)
        print(f"{name:28s} lsq offset {o:+6.1f} +- {oe:.1f}  median lsq err {np.median(de)*1e6:6.1f} ppm")
    dch, ech = L.delta(base[0], prod[0], eo, ep)
    print(f"baseline minus production LCData: {dch:+.1f} +- {ech:.1f} ppm; error ratio {np.median(base[1]/prod[1]):.4f}")
    for arg in sys.argv[2:]:
        lab, path = arg.split("=", 1)
        d, de = fit(v, load(path, v))
        o, oe = L.bar_offset(d, eo, v["d_pub"], ep)
        dch, ech = L.delta(d, base[0], eo, ep)
        r = np.median(de / base[1])
        print(f"{lab:28s} lsq offset {o:+6.1f} +- {oe:.1f}; change vs baseline {dch:+6.1f} +- {ech:.1f} ppm; "
              f"error ratio vs baseline {r:.4f} (range {np.min(de/base[1]):.3f}-{np.max(de/base[1]):.3f}); "
              f"implied ours/Xue {ratio0 * r:.3f}", flush=True)


if __name__ == "__main__":
    main()
