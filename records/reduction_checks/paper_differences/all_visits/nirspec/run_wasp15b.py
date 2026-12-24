"""WASP-15b: split ours-minus-Kirk et al. 2025 (Eureka! R100) into orbit, limb darkening and light curves.

Their orbit: a/R* 7.5263, inc 86.1373, t0 60336.166398 BMJD, P 3.7520997 (as in
records/reduction_checks/baseline_w15/offset_close.py, from Zenodo 14779026). Their per-bin quadratic coefficients
are recovered by fitting their own noiseless transit models (NRS*_transit_models in the record's R100 light-curve
file) with that orbit, rp, u1, u2 free; the recovered rp^2 must equal their table.
usage: run_wasp15b.py DET
"""

import sys

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L  # noqa: E402

REC = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/baseline_w15/published/light_curves_and_models/Eureka_r1/Eureka_WASP-15_R100_lightcurves.h5"
TAB = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/baseline_w15/published/transmission_spectra/Eureka_r1/WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat"
KOS = {  # recovered from their transit models (wasp15b/orbit_probe.log; residual < 1e-12)
    "nrs1": dict(t0=60336.166397745656, per=3.7520997, a=7.526265099437817, inc=86.13729456096713),
    "nrs2": dict(t0=60336.166484176654, per=3.7520997, a=7.545291555281626, inc=86.21717256981422),
}
KO = None
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/wasp15b"


def recover_ld(t, model, KO):
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.limb_dark, q.u, q.rp = KO["t0"], KO["per"], KO["a"], KO["inc"], 0, 90, "quadratic", [0.1, 0.1], 0.09
    m = batman.TransitModel(q, t)

    def r(p):
        q.rp, q.u = p[0], [p[1], p[2]]
        return m.light_curve(q) - model

    s = least_squares(r, [0.094, 0.1, 0.2], x_scale=[1e-3, 1e-2, 1e-2], xtol=1e-14, ftol=1e-14)
    return s.x, np.abs(s.fun).max()


def main():
    det = sys.argv[1]
    D = det.upper()
    KO = KOS[det]
    v = L.our_visit("WASP-15b", det)
    with h5py.File(REC) as h:
        t = np.array(h[f"{D}_time"])
        i, g = np.arange(t.size), np.isfinite(t)
        t = np.interp(i, i[g], t[g])
        lc, le = np.array(h[f"{D}_light_curves"]), np.array(h[f"{D}_light_curves_err"])
        tm = np.array(h[f"{D}_transit_models"])
        wl = np.array(h[f"{D}_wavelengths(micron)"])
    cen, hw, dep, _, _ = np.loadtxt(TAB, unpack=True)
    idx = [int(np.argmin(np.abs(wl - w))) for w in v["wave"]]
    if max(abs(wl[idx] - v["wave"])) > 2e-4:
        raise ValueError("bins do not match")
    tidx = [int(np.argmin(np.abs(cen - w))) for w in v["wave"]]
    rec = np.array([recover_ld(t, tm[k], KO) for k in idx], dtype=object)
    kld = np.array([r[0][1:] for r in rec])
    krp2 = np.array([r[0][0] ** 2 for r in rec])
    print(f"WASP-15b {det}: {len(idx)} bins; table offset {v['offset_table']:+.1f}; model residual max "
          f"{max(r[1] for r in rec):.2e}; recovered rp^2 - their table: max {np.abs(krp2 - dep[tidx]).max()*1e6:.2f} ppm")
    print(f"  pass-bar reference minus their .dat: max {np.abs(v['d_pub'] - dep[tidx]).max()*1e6:.2f} ppm")
    print(f"  our orbit a {v['orbit']['a']:.4f} inc {v['orbit']['inc']:.4f} t0 {v['orbit']['t0']:.6f}; theirs {KO}")
    print(f"  LD ours-theirs median du1 {np.median(v['ld'][:,0]-kld[:,0]):+.4f} du2 {np.median(v['ld'][:,1]-kld[:,1]):+.4f};"
          f" their u2 range {kld[:,1].min():.3f}-{kld[:,1].max():.3f}")
    kw = dict(steps=v["steps"], ramp=v["ramp"], clip=v["clip"])
    a = (v["time"], v["flux"], v["err"], v["mask"])
    rows = {"0 production emcee": v["d_emcee"]}
    rows["1 ours: our orbit, our LD"] = L.fit_all(*a, v["orbit"], v["ld"], **kw)[0]
    rows["2 ours: their orbit, our LD"] = L.fit_all(*a, KO, v["ld"], **kw)[0]
    rows["3 ours: our orbit, their LD"] = L.fit_all(*a, v["orbit"], kld, **kw)[0]
    rows["4 ours: their orbit, their LD"] = L.fit_all(*a, KO, kld, **kw)[0]
    nmask = np.zeros_like(lc[idx], dtype=bool)
    rows["T1 their LCs: their orbit, their LD"] = L.fit_all(t, lc[idx], le[idx], nmask, KO, kld)[0]
    rows["T2 their LCs: our orbit, our LD"] = L.fit_all(t, lc[idx], le[idx], nmask, v["orbit"], v["ld"])[0]
    cut = [(520, 685)]  # the last 165 integrations, where their images carry no cosmic-ray flags (errors_found.md item 1)
    kwc = dict(kw, clip=list(v["clip"]) + cut)
    rows["6 ours: their orbit+LD, last 165 ints cut"] = L.fit_all(*a, KO, kld, **kwc)[0]
    rows["T3 their LCs: their orbit+LD, last 165 ints cut"] = L.fit_all(t, lc[idx], le[idx], nmask, KO, kld, clip=cut)[0]
    eo, ep, dp = v["e_ours"], v["e_pub"], v["d_pub"]
    print(f"  {'rung':40s} offset vs table (ppm)   change vs rung 1 (ppm)")
    for k, d in rows.items():
        off, oe = L.bar_offset(d, eo, dp, ep)
        dm, de = L.delta(d, rows["1 ours: our orbit, our LD"], eo, ep)
        print(f"  {k:40s} {off:+8.1f} +- {oe:4.1f}       {dm:+8.1f} +- {de:4.1f}")
    dd, de = L.delta(rows["6 ours: their orbit+LD, last 165 ints cut"], rows["T3 their LCs: their orbit+LD, last 165 ints cut"], eo, ep)
    print(f"  with the last 165 integrations cut on both, ours minus theirs (same recipe): {dd:+.1f} +- {de:.1f} ppm")
    print(f"  median per-bin (production - pub) {np.median(v['d_emcee'] - dp) * 1e6:+.1f} ppm")
    np.savetxt(f"{OUT}/{det}_their_ld.csv", kld, delimiter=",", header="u1,u2 recovered from their transit models")


if __name__ == "__main__":
    main()
