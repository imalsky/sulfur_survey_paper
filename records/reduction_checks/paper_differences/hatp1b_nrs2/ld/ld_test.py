"""HAT-P-1b NRS2 limb darkening as Ashtari et al. 2026 state it for the Eureka! spectrum (ashtari26.txt:284-290):
ExoTiC-LD, MPS2 grid, nearest point Teff 5980, log g 4.5, [M/H] 0.0, computed the stock Eureka! 1.4 way (no band
repairs; the G395H polynomial-throughput branch, generate_LD.py) with minmu 0.1 or 0.0. Our production light curves
are refitted (least squares, our orbit, c0 + c1) with (a) production LD, (b) MPS2 stock LD fixed, (c) free u in 0-1.
Each against production (a): paired slope and the step at 4.65 um; and published Eureka! minus each.
usage: ld_test.py NPROC
"""
import os
import sys
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402

OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/ld"
GRIDS = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/reduction_reference_files/exotic_ld_data"
LC = fl.load("nrs2")


def mps2_u(mu_min):
    from exotic_ld import StellarLimbDarkening

    sld = StellarLimbDarkening(M_H=0.0, Teff=5980, logg=4.5, ld_model="mps2", ld_data_path=GRIDS,
                               interpolate_type="nearest", ld_data_version="", verbose=0)
    tw, tp = sld._read_sensitivity_data("JWST_NIRSpec_G395H")
    use = np.logical_or(tw > 32000, tw < 30000)
    poly = np.polyfit(tw[use], tp[use], deg=7)
    wpoly = np.linspace(2.733e4, tw[0], 10000)
    tpoly = np.clip(np.polyval(poly, wpoly) - 0.015, 0, None)
    cw, ct = np.append(wpoly, tw), np.append(tpoly, tp)
    lows = np.append(LC["wave_low"], LC["wave_hi"][-1])  # stock: band to the next bin's lower edge
    return np.array([sld.compute_quadratic_ld_coeffs([lows[i] * 1e4, lows[i + 1] * 1e4], "custom", cw, ct,
                                                     mu_min=mu_min) for i in range(len(LC["wave_low"]))])


def fit_all(args):
    u, free = args
    return np.array([fl.Fitter(LC, ch, u[ch]).fit(free_u=free)["rp"] ** 2 * 1e6 for ch in range(len(u))])


def step(y, w):
    up = w > 4.65
    return y[up].mean() - y[np.logical_not(up)].mean()


if __name__ == "__main__":
    u01, u00 = mps2_u(0.1), mps2_u(0.0)
    cases = {"production": (LC["ld_quad"], False), "mps2_stock_mu01": (u01, False), "mps2_stock_mu00": (u00, False),
             "free_u": (LC["ld_quad"], True)}
    with Pool(int(sys.argv[1])) as p:
        res = dict(zip(cases, p.map(fit_all, list(cases.values()))))
    W = 0.5 * (LC["wave_low"] + LC["wave_hi"])
    _, dE, _ = fl.reference("NRS2", "EurTD")
    d0 = res["production"]
    lines = [f"LD u1 at blue/red end: production {LC['ld_quad'][0, 0]:.3f}/{LC['ld_quad'][-1, 0]:.3f}, "
             f"mps2 mu0.1 {u01[0, 0]:.3f}/{u01[-1, 0]:.3f}"]
    for k, d in res.items():
        y = d - d0
        e = dE - d
        lines.append(f"{k}: minus production slope {np.polyfit(W - W.mean(), y, 1)[0]:+.1f} ppm/um, step {step(y, W):+.1f}, "
                     f"mean {y.mean():+.1f}; Eureka! minus this slope {np.polyfit(W - W.mean(), e, 1)[0]:+.1f}, "
                     f"step {step(e, W):+.1f}; corr(this - production, Eureka! - production) "
                     f"{np.corrcoef(y, dE - d0)[0, 1] if np.std(y) > 0 else np.nan:.3f}")
    np.savetxt(f"{OUT}/ld_test_depths.csv.tmp", np.column_stack([W] + list(res.values()) + [u01, u00]), delimiter=",",
               header="wave," + ",".join(res) + ",u1_mps2_mu01,u2_mps2_mu01,u1_mps2_mu00,u2_mps2_mu00")
    os.replace(f"{OUT}/ld_test_depths.csv.tmp", f"{OUT}/ld_test_depths.csv")
    with open(f"{OUT}/ld_test.log.tmp", "w") as f:
        f.write("\n".join(lines) + "\n")
    os.replace(f"{OUT}/ld_test.log.tmp", f"{OUT}/ld_test.log")
    print("\n".join(lines))
