"""Best fits of simpler models to the five MIRI planets, with the MIRI offset free and at zero.

usage: python simpler_models.py CASE PROCESSES   (petitRADTRANS python; about 25 min on 14 CPUs a planet)
Both measured count effects are taken off the MIRI depths. Three starts a fit; the best is printed first.
"""

import csv, sys, time, json, numpy as np
from pathlib import Path
from multiprocessing import Pool
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/so2_significance")
import gas_removal as gr

D = Path("/scratch/imalsky/unknowns/")
O = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/output/survey/")
V = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/")
N = {
    "hd209458b": "HD209458b",
    "wasp80b": "WASP-80b",
    "wasp107b": "WASP-107b",
    "wasp39b": "WASP-39b",
    "hatp12b": "HAT-P-12b",
}
c = sys.argv[1]
folder = O / f"{c}_all_nautilus" if c in ("hd209458b", "wasp80b") else D / "ck" / c
if not (folder / "observations.npz").exists():
    import shutil

    shutil.copy(D / f"ck/{c}.obs.npz", folder / "observations.npz")
o = {k: v for k, v in np.load(folder / "observations.npz").items()}
g = o["group"].astype(str)
m = g == "MIRI"
s = o["sigma"]
C = (o["correlation"] if "correlation" in o else np.eye(s.size)) * np.outer(s, s)
_r = list(csv.reader(open(V / f"{N[c]}_MIRI_LRS/spectrum/MIRI_LRS_MIRIMAGE_R100_shared_err.csv")))
S = {k: np.array([float(x[i]) for x in _r[1:]]) for i, k in enumerate(_r[0])}
a, b = [
    np.where(m, np.interp(o["wl"], S["wave"], S[k] * 2 * S["rp/rs"]), 0)
    for k in ("rp/rs_after_reset", "rp/rs_count_rate")
]
y = o["depth"] + a + b
C = C + 0.3**2 * np.outer(a, a) + 0.4**2 * np.outer(b, b)
L = np.linalg.inv(np.linalg.cholesky(C))
gr_names = list(dict.fromkeys(g))
cfg = json.loads((folder / "config.json").read_text())
ref = cfg["offset_reference"]
cases = {}


def names(kind):
    """Free parameters of a model kind (equilibrium gases, mineral cloud, patchy cloud) and their prior ranges."""
    eq, mie, patch = kind
    p = {
        "ln_r": cfg["prior_lnR0"],
        "mass": (1 - 3 * cfg["prior_lnM_sigma"], 1 + 3 * cfg["prior_lnM_sigma"]),
        "log_cloud": cfg["prior_log10kappa_cloud"],
        "cloud_slope": cfg["prior_cloud_alpha"],
        "log_so2": (-12, -2),
    }
    if eq:
        bz = np.log10(cfg["baseline_metallicity_solar"])
        p |= {
            "log_z": tuple(bz + np.array(cfg["prior_lnZ"]) / np.log(10)),
            "c_to_o": (0.026, 1.19),
            "t_irr": cfg["prior_Tirr"],
            "t_int": cfg["prior_Tint"],
            "log_kappa": cfg["prior_log10kappa"],
            "log_gamma": cfg["prior_log10gamma"],
        }
    else:
        p |= {k: (-12, -0.5) for k in gr.FREE_GASES} | {"t": (300, 2200)}
    if mie:
        p |= {"log_mie": cfg["prior_log10X_mie"], "log_r_mie": cfg["prior_log10r_mie"]}
    if patch:
        p |= {"phi": (0, 1)}
    return p


def depth(p, kind):
    """Model depth of the bins, or None where the model fails."""
    q = dict(p)
    if not kind[1]:
        q |= {"log_mie": -30, "log_r_mie": -1.0}
    cs = cases[kind[0]]
    d = cs.depth(q)
    if d is None:
        return None
    if kind[2]:
        d0 = cs.depth(q | {"log_cloud": -30, "log_mie": -30})
        return None if d0 is None else p["phi"] * d + (1 - p["phi"]) * d0
    return d


def job(a):
    """One least-squares fit from the best of 40 random starts, offsets solved exactly."""
    kind, free, seed = a
    pr = names(kind)
    k = list(pr)
    lo, hi = np.array([pr[x] for x in k], float).T
    rng = np.random.default_rng(seed)
    U = np.array([(g == q) for q in gr_names if q != ref and (free or q != "MIRI")], float)
    LU = L @ U.T
    Q = np.linalg.qr(LU)[0] if len(U) else np.zeros((len(y), 0))
    sm = cfg["prior_lnM_sigma"]

    def f(x):
        p = dict(zip(k, lo + (hi - lo) * x))
        d = depth(p, kind)
        if d is None:
            return np.full(len(y) + 1, 1e3)
        r = L @ (y - d)
        return np.append(r - Q @ (Q.T @ r), (p["mass"] - 1) / sm)

    best = None
    for _ in range(40):
        x = rng.uniform(0.15, 0.85, len(k))
        x[k.index("ln_r")] = rng.uniform(0.4, 0.6)
        x[k.index("mass")] = 0.5
        if "H2O" in k:
            x[k.index("H2O")] = rng.uniform(0.7, 0.88)
            x[k.index("t")] = rng.uniform(0.1, 0.5)
        v = f(x)
        v = v @ v
        if best is None or v < best[0]:
            best = (v, x)
    r = least_squares(f, best[1], bounds=(0, 1), diff_step=2e-3, x_scale=0.1, max_nfev=60)
    p = dict(zip(k, lo + (hi - lo) * r.x))
    d = depth(p, kind)
    w = L @ (y - d)
    off = {}
    if len(U):
        z = np.linalg.lstsq(LU, w, rcond=None)[0]
        cov = np.linalg.inv(LU.T @ LU)
        off = {
            q: (z[i] * 1e6, cov[i, i] ** 0.5 * 1e6)
            for i, q in enumerate([q for q in gr_names if q != ref and (free or q != "MIRI")])
        }
    return kind, free, seed, 2 * r.cost, off, p, d


if __name__ == "__main__":
    n = int(sys.argv[2])
    t = time.time()
    for e in ("equilibrium", "free"):
        cases[e == "equilibrium"] = gr.Case(folder, e)
    print(c, "bins", len(y), "loaded %.0f s" % (time.time() - t), flush=True)
    pp = {k: (v[0] + v[1]) / 2 for k, v in names((False, True, False)).items()}
    pp |= {
        "H2O": -3,
        "CO": -3.5,
        "CO2": -5,
        "CH4": -6,
        "NH3": -7,
        "HCN": -8,
        "H2S": -5,
        "t": 900,
        "log_mie": -8,
        "log_cloud": -3,
        "log_so2": -8,
    }
    t = time.time()
    depth(pp, (False, True, False))
    print("one spectrum %.2f s" % (time.time() - t), flush=True)
    if n == 0:
        sys.exit()
    K = [(True, True, False), (False, True, False), (False, False, False)]
    J = [(k, fr, sd) for sd in range(3) for k in K for fr in (True, False)]
    R = []
    with Pool(n) as q:
        for r in q.imap_unordered(job, J):
            R.append(r)
    out = {}
    for k in K:
        for fr in (True, False):
            z = sorted((r for r in R if r[0] == k and r[1] == fr), key=lambda r: r[3])
            b0 = z[0]
            print(
                f"{c} {'equilibrium' if k[0] else 'free gases '} mineral {k[1]:d}"
                f" MIRI offset {'free' if fr else 'zero'}: chi2 {b0[3]:.1f}"
                f" (others {[round(float(x[3]), 1) for x in z[1:]]}) offsets",
                {str(q): "%.0f+-%.0f" % v for q, v in b0[4].items()},
                {q: round(float(v), 2) for q, v in b0[5].items()},
                flush=True,
            )
            out[f"{k[0]:d}{k[1]:d}{k[2]:d}{fr:d}"] = b0[6]
    np.savez(D / f"prtfit_{c}.npz", y=y, wl=o["wl"], s=s, g=g, **out)
    print("minutes %.1f" % ((time.time() - t) / 60))
