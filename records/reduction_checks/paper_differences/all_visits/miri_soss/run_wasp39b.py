"""WASP-39b: split ours-minus-Carter et al. 2024 into fit recipe (orbit, limb darkening) and light curves.

Carter et al. 2024 orbit: juliet joint fit, Zenodo 10161743 2_WHITE_LIGHT_CURVES/priors-and-posteriors/posteriors.dat
(P 4.0552842518, a/R* 11.3904973685, b 0.4497905049, t0 2459791.6120684328 BJD_TDB); their limb darkening: the
exotic-ld_quad of their R100 Stage 4 files (3_SPECTROSCOPIC_LIGHT_CURVES/<mode>/R100/), fixed; line baseline.
usage: run_wasp39b.py TARGET DET RECORD_MODE
"""

import sys

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib as L  # noqa: E402

ZEN = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/depth_offsets/carter/ZENODO"
P, A, B, T0 = 4.0552842518, 11.3904973685, 0.4497905049, 2459791.6120684328 - 2400000.5
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss"


def carter_orbit(tmid):
    n = np.round((tmid - T0) / P)
    return dict(t0=T0 + n * P, per=P, a=A, inc=L.inc_from_b(A, B))


def main():
    target, det, mode = sys.argv[1:4]
    v = L.our_visit(target, det)
    with h5py.File(f"{ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/{mode}/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h:
        rt = h["time"][()].astype(float)
        rf, re_, rm = (h[k][()].astype(float) for k in ("data", "err", "mask"))
        rm = rm.astype(bool)
        rld = h["exotic-ld_quad"][()].astype(float)
        rlo = h["wave_low"][()].astype(float)
    tab = pd.read_csv(f"{ZEN}/4_TRANSMISSION_SPECTRA/Fixed_LimbDarkening/{mode}/R100.csv")
    idx = [int(np.argmin(np.abs(rlo - a))) for a in v["lo"]]
    if max(abs(rlo[idx] - v["lo"])) > 2e-4:
        raise ValueError(f"bins do not match: {max(abs(rlo[idx] - v['lo']))}")
    tidx = [int(np.argmin(np.abs(tab["wave_low"].to_numpy() - a))) for a in v["lo"]]
    d_tab = tab["rp/rs"].to_numpy()[tidx] ** 2
    if not np.allclose(d_tab, v["d_pub"], atol=1e-9):
        print("NOTE: record table differs from the pass-bar reference:",
              np.abs(d_tab - v["d_pub"]).max() * 1e6, "ppm max")
    co = carter_orbit(v["orbit"]["t0"])
    print(f"{target} {det}: {len(v['wave'])} bins; table offset {v['offset_table']:+.1f} ppm; funcs {v['funcs']}; "
          f"steps {v['steps']}; clip {v['clip']}")
    print(f"  our orbit  a {v['orbit']['a']:.4f} inc {v['orbit']['inc']:.4f} t0 {v['orbit']['t0']:.6f}")
    print(f"  Carter     a {co['a']:.4f} inc {co['inc']:.4f} t0 {co['t0']:.6f}")
    print(f"  LD ours-Carter median du1 {np.median(v['ld'][:,0]-rld[idx,0]):+.4f} du2 {np.median(v['ld'][:,1]-rld[idx,1]):+.4f}")
    kw = dict(steps=v["steps"], ramp=v["ramp"], clip=v["clip"])
    eo, ep, dp = v["e_ours"], v["e_pub"], v["d_pub"]
    rows = {}
    rows["0 production emcee"] = v["d_emcee"]
    rows["1 ours: our orbit, our LD"] = L.fit_all(v["time"], v["flux"], v["err"], v["mask"], v["orbit"], v["ld"], **kw)[0]
    rows["2 ours: Carter orbit, our LD"] = L.fit_all(v["time"], v["flux"], v["err"], v["mask"], co, v["ld"], **kw)[0]
    rows["3 ours: our orbit, Carter LD"] = L.fit_all(v["time"], v["flux"], v["err"], v["mask"], v["orbit"], rld[idx], **kw)[0]
    rows["4 ours: Carter orbit, Carter LD"] = L.fit_all(v["time"], v["flux"], v["err"], v["mask"], co, rld[idx], **kw)[0]
    if v["steps"] or v["clip"]:
        rows["5 ours: Carter orbit+LD, no step, no clip"] = L.fit_all(
            v["time"], v["flux"], v["err"], v["mask"], co, rld[idx])[0]
    rsel = (rf[idx], re_[idx], rm[idx])
    rows["T1 record LCs: Carter orbit, Carter LD"] = L.fit_all(rt, *rsel, co, rld[idx])[0]
    rows["T2 record LCs: our orbit, our LD"] = L.fit_all(rt, *rsel, v["orbit"], v["ld"])[0]
    rows["T3 record LCs: our orbit+LD, our step"] = L.fit_all(rt, *rsel, v["orbit"], v["ld"], steps=v["steps"])[0]
    rows["T4 record LCs: Carter orbit+LD, our step"] = L.fit_all(rt, *rsel, co, rld[idx], steps=v["steps"])[0]
    print(f"  {'rung':48s} offset vs table (ppm)   change vs rung 1 (ppm)")
    for k, d in rows.items():
        off, oe = L.bar_offset(d, eo, dp, ep)
        dm, de = L.delta(d, rows["1 ours: our orbit, our LD"], eo, ep)
        print(f"  {k:48s} {off:+8.1f} +- {oe:4.1f}       {dm:+8.1f} +- {de:4.1f}")
    pd.DataFrame({"wave": v["wave"], "d_pub": dp, "e_pub": ep, "e_ours": eo, **{k: d for k, d in rows.items()}}).to_csv(
        f"{OUT}/{target}_{det}.csv", index=False)
    # medians, to see if outliers drive the weighted mean
    print(f"  median per-bin (production - pub) {np.median(rows['0 production emcee'] - dp) * 1e6:+.1f} ppm")


if __name__ == "__main__":
    main()
