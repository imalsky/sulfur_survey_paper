"""Limb-darkening preference with the orbit free: for our MPS-ATLAS and their poly-shifted table, fit one orbit (t0,
a/R*, i) shared by the 100 published-grid channels (rp, c0, c1 per channel, our 103-integration trim), minimising
the summed chi-square. Our production orbit was fitted to the white light with our limb darkening, so the fixed-orbit
comparison favours ours; this removes that. Writes logs/orbit_ld.csv and the per-channel depths at each best orbit.
"""

import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib322 as F  # noqa: E402

LOG = Path(__file__).resolve().parent / "logs"
LC = F.load()
NCH = len(LC["wave_low"])
_, U_TH = F.their_ld()
LDS = {"ours": LC["ld_quad"], "theirs": U_TH}


def one(args):
    ld, ch, orbit = args
    return F.Fitter(LC, ch, LDS[ld][ch], orbit=orbit).fit()


def total(x, ld, pool, keep=None):
    orbit = {"t0": F.OURS_ORBIT["t0"] + x[0] / 86400, "per": F.OURS_ORBIT["per"], "a": x[1], "inc": x[2]}
    if x[2] > 90:
        return 1e12
    res = pool.map(one, [(ld, ch, orbit) for ch in range(NCH)])
    if keep is not None:
        keep.extend(res)
    return sum(r["chi2"] for r in res)


if __name__ == "__main__":
    out = []
    prod = F.production()
    _, d_pub, e_pub = F.reference()
    _, _, d_peg, e_peg = F.pegasus()
    wave = prod.wave.to_numpy()
    with Pool(8) as pool:
        for ld in ("ours", "theirs"):
            x0 = [0.0, F.OURS_ORBIT["a"], F.OURS_ORBIT["inc"]]
            r = minimize(
                total,
                x0,
                args=(ld, pool),
                method="Nelder-Mead",
                options={
                    "xatol": 1e-3,
                    "fatol": 0.05,
                    "maxfev": 400,
                    "initial_simplex": [x0, [5, x0[1], x0[2]], [0, x0[1] + 0.1, x0[2]], [0, x0[1], x0[2] - 0.15]],
                },
            )
            res = []
            chi2 = total(r.x, ld, pool, res)
            d = np.array([v["rp"] ** 2 * 1e6 for v in res])
            s = F.bar_slope(wave, d, prod.e.to_numpy(), d_pub, e_pub)
            sp = F.bar_slope(wave, d, prod.e.to_numpy(), d_peg, e_peg)
            b = r.x[1] * np.cos(np.radians(r.x[2]))
            out.append(
                {
                    "ld": ld,
                    "dt0_s": r.x[0],
                    "a": r.x[1],
                    "inc": r.x[2],
                    "b": b,
                    "chi2": chi2,
                    "nfev": r.nfev,
                    "slope": s["slope"],
                    "n_scaled": s["n_sigma"],
                    "slope_peg": sp["slope"],
                    "n_scaled_peg": sp["n_sigma"],
                }
            )
            print(out[-1], flush=True)
            pd.DataFrame({"wave": wave, "d": d}).to_csv(LOG / f"orbit_ld_depths_{ld}.csv", index=False)
    o = pd.DataFrame(out)
    o.to_csv(LOG / "orbit_ld.csv", index=False)
    print("chi2 theirs - ours at each best orbit: %+.1f" % (o.chi2[1] - o.chi2[0]))
    print(
        "our production orbit: a %.4f i %.4f b %.4f; their epf a 12.65 i 88.985 b %.4f; Table 1 a %.4f i %.4f b %.4f"
        % (
            F.OURS_ORBIT["a"],
            F.OURS_ORBIT["inc"],
            F.OURS_ORBIT["a"] * np.cos(np.radians(F.OURS_ORBIT["inc"])),
            12.65 * np.cos(np.radians(88.985)),
            F.TABLE1_ORBIT["a"],
            F.TABLE1_ORBIT["inc"],
            F.TABLE1_ORBIT["a"] * np.cos(np.radians(F.TABLE1_ORBIT["inc"])),
        )
    )
