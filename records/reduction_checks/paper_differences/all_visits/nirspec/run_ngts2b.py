"""NGTS-2b: split ours-minus-Fairman et al. 2026 Tiberius R100 into orbit, limb darkening and light curves.

Their orbit: Table 1 Tiberius weighted mean (records/planet_papers/pdf/fairman26.txt): a/R* 7.709, i 87.276,
T0 60501.389230 (BMJD_TDB); P 4.5111230. ngts2b/probe.log recovers the same orbit from their best-fit models.
Their quadratic coefficients (Stagger via ExoTiC-LD, both fixed) are recovered per channel from their noiseless
best-fit models (transit x line; Zenodo 18864528 Tiberius products), orbit held.
usage: run_ngts2b.py DET
"""

import sys

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L  # noqa: E402

R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/depth_offsets/ngts2b/rec/NGTS2b/"
KO = dict(t0=60501.389230, per=4.5111230, a=7.709, inc=87.276)


def recover_ld(t, M):
    g = M > 0
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.limb_dark = KO["t0"], KO["per"], KO["a"], KO["inc"], 0, 90, "quadratic"
    q.rp, q.u = 0.1, [0.1, 0.2]
    m = batman.TransitModel(q, t[g])

    def r(p):
        q.rp, q.u = p[0], [p[1], p[2]]
        return m.light_curve(q) * (p[3] + p[4] * (t[g] - t.mean())) - M[g]

    s = least_squares(r, [0.099, 0.1, 0.2, 1.0, 0.0], x_scale=[1e-3, 1e-2, 1e-2, 1e-4, 1e-4], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    return s.x, np.abs(s.fun).max()


def main():
    det = sys.argv[1]
    v = L.our_visit("NGTS-2b", det)
    with h5py.File(R + f"NGTS-2b-Tiberius-spectroscopic-light-curves_{det}_R100.h5") as h:
        t = np.array(h["time"], dtype=float) - 2400000.5
        lc, le, M = (np.array(h[k], dtype=float) for k in ("wb_flux", "wb_flux_error", "wb_best_fit_model"))
        wl = np.array(h["central_wavelength"], dtype=float)
    idx = [int(np.argmin(np.abs(wl - w))) for w in v["wave"]]
    if max(abs(wl[idx] - v["wave"])) > 2e-4:
        raise ValueError(f"bins do not match {max(abs(wl[idx] - v['wave']))}")
    rec = [recover_ld(t, M[k]) for k in idx]
    kld = np.array([r[0][1:3] for r in rec])
    krp2 = np.array([r[0][0] ** 2 for r in rec])
    print(f"NGTS-2b {det}: {len(idx)} bins; table offset {v['offset_table']:+.1f}; model resid max {max(r[1] for r in rec):.1e}")
    print(f"  recovered rp^2 minus pass-bar reference: mean {np.mean(krp2 - v['d_pub'])*1e6:+.2f}, max |.| {np.abs(krp2 - v['d_pub']).max()*1e6:.2f} ppm")
    print(f"  our orbit a {v['orbit']['a']:.4f} inc {v['orbit']['inc']:.4f} t0 {v['orbit']['t0']:.6f}; theirs {KO}")
    print(f"  LD ours-theirs median du1 {np.median(v['ld'][:,0]-kld[:,0]):+.4f} du2 {np.median(v['ld'][:,1]-kld[:,1]):+.4f}")
    kw = dict(steps=v["steps"], ramp=v["ramp"], clip=v["clip"])
    a = (v["time"], v["flux"], v["err"], v["mask"])
    rows = {"0 production emcee": v["d_emcee"]}
    rows["1 ours: our orbit, our LD"] = L.fit_all(*a, v["orbit"], v["ld"], **kw)[0]
    rows["2 ours: their orbit, our LD"] = L.fit_all(*a, KO, v["ld"], **kw)[0]
    rows["3 ours: our orbit, their LD"] = L.fit_all(*a, v["orbit"], kld, **kw)[0]
    rows["4 ours: their orbit, their LD"] = L.fit_all(*a, KO, kld, **kw)[0]
    nm = lc[idx] == 0
    rows["T1 their LCs: their orbit, their LD"] = L.fit_all(t, lc[idx], le[idx], nm, KO, kld)[0]
    rows["T2 their LCs: our orbit, our LD"] = L.fit_all(t, lc[idx], le[idx], nm, v["orbit"], v["ld"])[0]
    eo, ep, dp = v["e_ours"], v["e_pub"], v["d_pub"]
    print(f"  {'rung':40s} offset vs table (ppm)   change vs rung 1 (ppm)")
    for k, d in rows.items():
        off, oe = L.bar_offset(d, eo, dp, ep)
        dm, de = L.delta(d, rows["1 ours: our orbit, our LD"], eo, ep)
        print(f"  {k:40s} {off:+8.1f} +- {oe:4.1f}       {dm:+8.1f} +- {de:4.1f}")
    dd, de = L.delta(rows["4 ours: their orbit, their LD"], rows["T1 their LCs: their orbit, their LD"], eo, ep)
    print(f"  light curves (rung 4 minus T1): {dd:+.1f} +- {de:.1f} ppm")
    print(f"  median per-bin (production - pub) {np.median(v['d_emcee'] - dp) * 1e6:+.1f} ppm")


if __name__ == "__main__":
    main()
