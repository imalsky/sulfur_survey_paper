"""HAT-P-12b: best fits with the MIRI offset free and at zero, with possible causes of the offset put in one at a time.

usage: python hatp12b_causes.py PROCESSES CASE[,CASE...]   (petitRADTRANS python; about 9 min a fit)
The model is the free-gas one of simpler_models.py without a mineral cloud, and starts at its two best fits.
"known" adds what plain sums give over optimal extraction on MIRI (plain_or_optimal.log) and the light of the planet's
night side at 900 K. "ld" also moves NIRISS by what a free limb-darkening strength gives (free_limb_darkening.log).
"""

import glob, sys, time
from multiprocessing import Pool

import h5py, numpy as np
from scipy.optimize import least_squares

NPROC, CASES = int(sys.argv[1]), sys.argv[2].split(",")
sys.argv = ["", "hatp12b", "0"]
import simpler_models as sm

U = "/scratch/imalsky/unknowns/"
V = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-12b_MIRI_LRS/"
T_STAR, T_NIGHT = 4650.0, 900.0  # K
GASES = ("H2O", "CO", "CO2", "CH4", "NH3", "HCN", "H2S")
START = [  # best fits of simpler_models.log with the offset at zero and free
    dict(zip(GASES, (-2.37, -1.95, -4.27, -6.63, -11.2, -11.9, -3.13)))
    | {"ln_r": 0, "mass": 0.98, "log_cloud": -2.29, "cloud_slope": 0.87, "log_so2": -6.92, "t": 600},
    dict(zip(GASES, (-2.28, -2.2, -4.02, -6.71, -11.9, -7.5, -3.3)))
    | {"ln_r": 0, "mass": 0.99, "log_cloud": -2.56, "cloud_slope": 0.54, "log_so2": -6.46, "t": 512},
]
wl, group = sm.o["wl"], sm.g
miri, niriss, g395 = (group == k for k in ("MIRI", "NIRISS", "G395M"))
star = {k: v for k, v in np.load(U + "ck/hatp12b_star.npz").items()}  # ln band flux of PHOENIX stars, log g 4.61


def planck_shape(t):
    """Black-body radiance at the bins up to a factor common to all temperatures."""
    return 1 / (np.exp(14387.77 / (wl * t)) - 1)


def spot_contrast(t):
    """One minus the flux of a spot of temperature ``t`` over the star's."""
    ln = [[np.interp(q, star["teff"], f) for f in star["lnf"].T] for q in (t, T_STAR)]
    return 1 - np.exp(np.subtract(*ln))


def sky_dilution():
    """Depth that 1 % of the sky left under the MIRI trace takes away."""
    d = np.load(U + "bfe/HAT-P-12b.npz")  # linearised counts, blocks of 8 rows
    f = sorted(glob.glob(V + "mirimage/Stage3/*/ap5_bg11/*SpecData.h5"))[-1]
    w = np.full(416, np.nan)
    with h5py.File(f) as h:
        w[h["x"][:]] = h["wave_1d"][:]
    w = np.nanmean(w[140:396].reshape(32, 8), 1)
    light = np.nanmedian(d["pix"][:, 140] - d["pix"][:, 10], 0)[:, 1:-1].sum(1)
    sky = np.nanmedian(d["bg"][:, 140] - d["bg"][:, 10], 0) * 11 * 8
    i = np.argsort(np.where(np.isfinite(w), w, 99))[: np.isfinite(w).sum()]
    return np.where(miri, 0.01 * np.interp(wl, w[i], (sky / light)[i]) * sm.y, 0)


extraction = np.array([(5.25, 64, 16), (5.75, 76, 22), (6.5, 26, 22), (7.75, -4, 30), (9.25, 31, 58)]).T
line = np.polyfit(extraction[0], extraction[1], 1, w=1 / extraction[2])
known = np.where(miri, np.polyval(line, wl), 0) * 1e-6 + sm.y**2 * planck_shape(T_NIGHT) / planck_shape(T_STAR)
limb = np.where(niriss, np.interp(wl, [1.06, 1.57, 2.33], [-26, -44, -29]), 0) * 1e-6
every = np.ones(len(wl), bool)
CASE = {  # added to the depths, spot covers (0 none, 1 one for all, 3 one a visit), free sky, bins used
    "known": (known, 0, False, every),
    "ld": (known + limb, 0, False, every),
    "spots": (known, 1, False, every),
    "ld_spots": (known + limb, 1, False, every),
    "spots_all": (known, 3, False, every),
    "sky": (known, 0, True, every),
    "nososs": (known, 0, False, g395 | miri),
    "nonrs": (known, 0, False, niriss | miri),
    "sossblue": (known, 0, False, np.logical_not(niriss & (wl > 2.2))),
}


def job(a):
    """One least-squares fit; offsets (and the sky) are solved exactly."""
    case, free, start = a
    add, spots, sky, use = CASE[case]
    y = sm.y + add
    L = np.linalg.inv(np.linalg.cholesky(sm.C[np.ix_(use, use)]))
    prior = sm.names((False, False, False))
    model = list(prior)
    prior |= {"t_spot": (3000, 4500)} if spots else {}
    prior |= {f"cover{i}": (0, 0.3) for i in range(spots)}
    k = list(prior)
    lo, hi = np.array([prior[q] for q in k], float).T
    seen = [q for q in ("NIRISS", "G395M", "MIRI") if (use & (group == q)).any()][1:]
    A = [1.0 * (group == q)[use] for q in seen if free or q != "MIRI"] + ([sky_dilution()[use] * 1e4] if sky else [])
    A = L @ np.array(A).T if A else np.zeros((use.sum(), 0))
    Q = np.linalg.qr(A)[0]

    def whitened(x):
        """Whitened residuals before the offsets, and the parameters."""
        p = dict(zip(k, lo + (hi - lo) * x))
        d = sm.depth({q: p[q] for q in model}, (False, False, False))
        if d is None:
            return None, p
        if spots:
            cover = p["cover0"] if spots == 1 else np.select([niriss, g395, miri], [p[f"cover{i}"] for i in range(3)])
            d = d / (1 - cover * spot_contrast(p["t_spot"]))
        return L @ (y - d)[use], p

    def residuals(x):
        """Residuals with the offsets solved, and the mass prior."""
        r, p = whitened(x)
        if r is None:
            return np.full(use.sum() + 1, 1e3)
        return np.append(r - Q @ (Q.T @ r), (p["mass"] - 1) / sm.cfg["prior_lnM_sigma"])

    first = START[start] | {"t_spot": 3700 if start else 4100} | {f"cover{i}": 0.03 for i in range(3)}
    x = np.clip((np.array([first[q] for q in k]) - lo) / (hi - lo), 0.02, 0.98)
    r = least_squares(residuals, x, bounds=(0, 1), diff_step=2e-3, x_scale=0.1, max_nfev=40)
    w, p = whitened(r.x)
    z = np.linalg.lstsq(A, w, rcond=None)[0] * 1e6
    e = np.diag(np.linalg.pinv(A.T @ A)) ** 0.5 * 1e6
    s = np.diag(np.linalg.pinv(r.jac.T @ r.jac)) ** 0.5 * (hi - lo)
    show = ("log_cloud", "cloud_slope", "H2O", "CH4", "t", "t_spot", "cover0", "cover1", "cover2")
    return (
        f"{case:9s} offset {'free' if free else 'zero'} start {start}: chi2 {2 * r.cost:.1f} for {use.sum()} bins,"
        f" offsets {[(round(q), round(v)) for q, v in zip(z, e)]}, "
        f"{ {q: (round(float(p[q]), 3), round(float(v), 3)) for q, v in zip(k, s) if q in show} }"
    )


if __name__ == "__main__":
    t = time.time()
    sm.cases[False] = sm.gr.Case(sm.folder, "free")
    with Pool(NPROC) as pool:
        for r in pool.imap_unordered(job, [(c, f, s) for c in CASES for f in (True, False) for s in (0, 1)]):
            print(r, f"{(time.time() - t) / 60:.0f} min", flush=True)
