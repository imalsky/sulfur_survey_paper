"""HAT-P-1b NRS1: split ours-minus-Ashtari et al. 2026 Eureka! (-24 ppm) into orbit, limb darkening and the rest.

Reuses records/reduction_checks/HAT-P-1b_checks/nrs2_slope/fitlib.py (least squares in Eureka! 1.4's model form,
reproduces production to ~1.6 ppm rms on NRS2) on our 41 NRS1 Stage 4 pub light curves.
Their stated choices: orbit Table A1 Eureka! column (joint white, a/R* 9.975, i 85.728, T0 2460633.22878);
limb darkening MPS-ATLAS set 2 at 5980 K -> node 6000/4.5/0.0 (Sec. 2.4), or free U(0, 1) (Fig. A2 caption).
Also: offsets of ours, and of their Eureka!, against their FIREFLy and Tswift spectra on NRS1.
usage: nrs1_rungs.py NPROC
"""

import multiprocessing
import sys

import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402

# our own joint NRS1+NRS2 white-light least-squares orbits (records/.../nrs2_slope/logs/s2_cases.log)
J_FIXED = {"t0": 60632.728851, "per": fl.PER_OURS, "a": 9.9957, "inc": 85.7510, "ecc": 0.0, "w": 90.0}
J_FREE = {"t0": 60632.728852, "per": fl.PER_OURS, "a": 9.9853, "inc": 85.7327, "ecc": 0.0, "w": 90.0}
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/round2/hatp1b"
DET = "nrs1"
LC = fl.load(DET)


def job(a):
    ch, u, orbit, free = a
    v = fl.Fitter(LC, ch, u, orbit=orbit).fit(free_u=free)
    return v["rp"] ** 2 * 1e6, v.get("u1", u[0]), v.get("u2", u[1]), v["chi2"]


def wmean(d, e):
    w = 1 / e**2
    m = np.sum(w * d) / np.sum(w)
    chi = np.sum(w * (d - m) ** 2) / (len(d) - 1)
    return m, np.sqrt(chi / np.sum(w))


def main():
    nproc = int(sys.argv[1])
    prod = fl.production(DET)
    w, dE, eE = fl.reference("NRS1", "EurTD")
    assert np.allclose(w, prod.wave, atol=1e-4), "bins differ"
    refs = {c: fl.reference("NRS1", c) for c in ("FireTD", "TswTD", "EurTD_raw")}
    for c, (w2, _, _) in refs.items():
        assert np.allclose(w2, prod.wave, atol=1e-3), c
    sld = StellarLimbDarkening(M_H=0.0, Teff=5980, logg=4.5, ld_model="mps2", ld_data_path=str(fl.HERE / "exotic_ld_data"),
                               interpolate_type="nearest", ld_data_version="", verbose=0)
    lo, hi = LC["wave_low"], LC["wave_hi"]
    u_mps2 = np.array([sld.compute_quadratic_ld_coeffs([a * 1e4, b * 1e4], "JWST_NIRSpec_G395H", mu_min=0.1)
                       for a, b in zip(lo, hi)])
    u_ours = LC["ld_quad"]
    print(f"HAT-P-1b NRS1: {len(prod)} bins; MPS2 node minus ours: du1 {np.mean(u_mps2[:,0]-u_ours[:,0]):+.4f} "
          f"du2 {np.mean(u_mps2[:,1]-u_ours[:,1]):+.4f} (max |.| {np.abs(u_mps2-u_ours).max():.4f})")
    print(f"  our orbit {fl.OURS_NRS1}\n  Table A1 {fl.TABLE_A1}")
    e = prod.e.to_numpy()
    # the published pipelines against each other and ours (pass-bar weights)
    print("  offsets (pass-bar weighted mean of A - B, ppm; error scaled by the scatter):")
    pairs = {"production - Eureka!": (prod.d.to_numpy(), e, dE, eE)}
    for c, (_, d2, e2) in refs.items():
        pairs[f"production - {c}"] = (prod.d.to_numpy(), e, d2, e2)
    pairs["FireTD - Eureka!"] = (refs["FireTD"][1], refs["FireTD"][2], dE, eE)
    pairs["TswTD - Eureka!"] = (refs["TswTD"][1], refs["TswTD"][2], dE, eE)
    pairs["TswTD - FireTD"] = (refs["TswTD"][1], refs["TswTD"][2], refs["FireTD"][1], refs["FireTD"][2])
    mean_ft = 0.5 * (refs["FireTD"][1] + refs["TswTD"][1])
    pairs["Eureka! - mean(Fire,Tsw)"] = (dE, eE, mean_ft, 0.5 * np.hypot(refs["FireTD"][2], refs["TswTD"][2]))
    for k, (a, ea, b, eb) in pairs.items():
        m, me = wmean(a - b, np.hypot(ea, eb))
        print(f"    {k:30s} {m:+7.1f} +- {me:4.1f}")
    cases = {
        "1 our orbit, our LD": (u_ours, fl.OURS_NRS1, False),
        "2 Table A1 orbit, our LD": (u_ours, fl.TABLE_A1, False),
        "3 our orbit, MPS2 node": (u_mps2, fl.OURS_NRS1, False),
        "4 Table A1 orbit, MPS2 node": (u_mps2, fl.TABLE_A1, False),
        "5 Table A1 orbit, LD free U(0,1) lsq": (u_mps2, fl.TABLE_A1, True),
        "6 our joint white, LD fixed, our LD": (u_ours, J_FIXED, False),
        "7 our joint white, LD free, our LD": (u_ours, J_FREE, False),
    }
    rows = {}
    with multiprocessing.Pool(nproc) as pool:
        for name, (u, orb, free) in cases.items():
            r = pool.map(job, [(ch, u[ch], orb, free) for ch in range(len(prod))], chunksize=1)
            rows[name] = np.array(r)
    base = rows["1 our orbit, our LD"][:, 0]
    print(f"  lsq rung 1 minus production: mean {np.mean(base - prod.d):+.2f}, rms {np.sqrt(np.mean((base-prod.d)**2)):.2f} ppm")
    print(f"  {'rung':40s} off vs Eureka!   vs FIREFLy   vs Tswift    change vs rung 1")
    for name, r in rows.items():
        d = r[:, 0]
        o = [wmean(d - ref, np.hypot(e, er)) for ref, er in ((dE, eE), refs["FireTD"][1:], refs["TswTD"][1:])]
        dd = d - base
        wq = 1 / np.hypot(e, eE) ** 2
        dmm = np.sum(wq * dd) / np.sum(wq)
        dme = np.sqrt(np.sum(wq * (dd - dmm) ** 2) / np.sum(wq)) / np.sqrt(len(dd))
        print(f"  {name:40s} {o[0][0]:+6.1f}+-{o[0][1]:4.1f} {o[1][0]:+6.1f}+-{o[1][1]:4.1f} {o[2][0]:+6.1f}+-{o[2][1]:4.1f}"
              f"  {dmm:+6.1f}+-{dme:.1f}  chi2 {r[:,3].sum():.1f}")
    pd.DataFrame({"wave": prod.wave, "prod": prod.d, "e": e, "eur": dE, "e_eur": eE, "fire": refs["FireTD"][1],
                  "tsw": refs["TswTD"][1], **{n.split()[0]: r[:, 0] for n, r in rows.items()},
                  "u1_free": rows["5 Table A1 orbit, LD free U(0,1) lsq"][:, 1],
                  "u2_free": rows["5 Table A1 orbit, LD free U(0,1) lsq"][:, 2],
                  "u1_mps2": u_mps2[:, 0], "u2_mps2": u_mps2[:, 1], "u1_ours": u_ours[:, 0], "u2_ours": u_ours[:, 1]}
                 ).to_csv(f"{OUT}/nrs1_rungs.csv", index=False)


if __name__ == "__main__":
    main()
