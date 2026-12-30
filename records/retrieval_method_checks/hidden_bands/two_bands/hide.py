"""Hide the bins of one CS2 band of WASP-107b, fit the rest with and without CS2, and score the hidden bins.

    python hide.py PROCESSES OUT < jobs.jsonl      (petitRADTRANS python)

Job keys: hide ("A", "B"), cs2 (bool), cloud ("mie", "top", "band"), without (detectors), data ({detector: published table number}),
survey_noise (true: MIRI's errors as in the survey fit, not the simulated ones).
"""

import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

PROCESSES, OUT = int(sys.argv[1]), Path(sys.argv[2])
ROOT = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
X = ROOT / "records/retrieval_method_checks/extra_gases"
sys.path.insert(0, str(X))
sys.argv = ["band_shapes.py", "/scratch/imalsky/unknowns/ck2/wasp107b", str(X / "start_wasp107b.json"),
            str(ROOT / "data/inhouse_reductions/WASP-107b_MIRI_LRS/spectrum/MIRI_LRS_MIRIMAGE_R100_shared_err.csv"), "1"]  # fmt: skip
import band_shapes as B

NOISE = str(X / "miri_noise_wasp107b.csv")
HIDE = {"A": (("MIRI",), 6.25, 7.0), "B": (("F444W", "NRS2"), 4.47, 4.86)}
CLOUD = {"mie": {}, "top": {"free": {"log_p_ceiling": -3.95}, "start": {"log_mie": -3.8}},
         "band": {"free": {"band_um": 8.6, "band_width": 1.1, "band_log_k": -1.3}, "fixed": {"log_mie": -10.9, "log_r_mie": -2}}}  # fmt: skip
Y0, COV0, O, G = B.Y.copy(), B.COV.copy(), B.O, B.GROUP
PRIOR_INFO = 12.0  # one over the variance of a uniform prior on 0 to 1


def table(number):
    """Wavelength (um), depth and error of a NASA Exoplanet Archive table."""
    lines = (ROOT / f"records/published_spectra/raw/WASP-107b/WASP_107_b_3.12045_{number}.tbl").read_text().splitlines()
    head = next(x for x in lines if x.startswith("|"))
    edge = [i for i, ch in enumerate(head) if ch == "|"]
    names = [x.strip() for x in head.strip("|").split("|")]
    rows = [x for x in lines if x and x[0] not in "|\\"]

    def col(n):
        i = names.index(n)
        return np.array([float(x[edge[i] : edge[i + 1]].strip() or "nan") for x in rows])

    return col("CENTRALWAVELNG"), col("PL_TRANDEP") / 100, col("PL_TRANDEPERR1") / 100


def swap(data):
    """Our depths and errors, with some detectors' replaced by published ones averaged in our bins."""
    y, cov = Y0.copy(), COV0.copy()
    for det, number in data.items():
        wl, d, e = table(number)
        for i in np.flatnonzero(G == det):
            k = (wl >= O["wl_lo"][i]) & (wl < O["wl_hi"][i]) & np.isfinite(d)
            cov[i], cov[:, i] = 0, 0
            if k.any():
                w = 1 / e[k] ** 2
                y[i], cov[i, i] = (w * d[k]).sum() / w.sum(), 1 / w.sum()
            else:
                cov[i, i] = 1.0  # no published bin here: no weight
    return y, cov


def one(job):
    t0 = time.time()
    B.Y, B.COV = swap(job.get("data", {}))
    c = CLOUD[job["cloud"]]
    without = job.get("without", [])
    j = {
        "free": c.get("free", {}) | ({"CS2": -5.6} if job["cs2"] else {}),
        "start": c.get("start", {}),
        "fixed": c.get("fixed", {}),
        "without": without,
    }
    if not job.get("survey_noise"):
        j["miri_noise"] = NOISE
    f = B.Fit(j)
    cov = f.errors.copy()
    alive = np.isin(G, without, invert=True) & (np.diag(cov) < 1)
    det, lo, hi = HIDE[job["hide"]]
    h = np.isin(G, det) & (O["wl_lo"] >= lo) & (O["wl_hi"] <= hi) & alive
    train = alive & np.logical_not(h)
    out = np.logical_not(train)
    c2 = cov.copy()
    c2[out], c2[:, out] = 0, 0
    c2[out, out] = 1.0  # no weight
    f.white = np.linalg.inv(np.linalg.cholesky(c2))
    f.nuisance = f.nuisance[:, np.abs(f.nuisance[train]).max(0) > 0]
    f.basis = np.linalg.qr(f.white @ f.nuisance)[0]
    n_eval = [0]

    def residual(x):
        n_eval[0] += 1
        p = f.full(x)
        d = f.depth(p)
        if d is None:
            return np.full(len(B.Y) + 1, 1e3)
        r = f.white @ (B.Y - d)
        return np.append(r - f.basis @ (f.basis.T @ r), (p["mass"] - 1) / B.CASE.config["prior_lnM_sigma"])

    s = np.array([j["start"].get(k, v) for k, v in f.free.items()])
    x0 = np.clip((s - f.lo) / (f.hi - f.lo), 1e-3, 1 - 1e-3)
    r = B.least_squares(residual, x0, bounds=(0, 1), diff_step=2e-3, x_scale=0.1, max_nfev=60)
    p, d = f.full(r.x), f.depth(f.full(r.x))
    J = []
    for i in range(r.x.size):
        step = 2e-3 if r.x[i] < 0.99 else -2e-3
        x = r.x.copy()
        x[i] += step
        e = f.depth(f.full(x))
        J.append(np.zeros_like(d) if e is None else (e - d) / step)
    J = np.array(J + [*f.nuisance.T]).T  # every free number, then the offsets
    n = r.x.size
    prior = np.zeros(J.shape[1])
    prior[:n] = PRIOR_INFO
    m = list(f.free).index("mass")
    prior[m] += ((f.hi - f.lo)[m] / B.CASE.config["prior_lnM_sigma"]) ** 2
    A = f.white[np.ix_(train, train)] @ J[train]
    S = np.linalg.inv(A.T @ A + np.diag(prior))
    z = np.linalg.lstsq(f.white @ f.nuisance, f.white @ (B.Y - d), rcond=None)[0]
    e = B.Y - d - f.nuisance @ z
    K = np.linalg.solve(cov[np.ix_(train, train)], cov[np.ix_(train, h)]).T
    mean, L = e[h] - K @ e[train], J[h] - K @ J[train]
    V = cov[np.ix_(h, h)] - K @ cov[np.ix_(train, h)] + L @ S @ L.T

    def score(k):
        a, v = mean[k], V[np.ix_(k, k)]
        chi = float(a @ np.linalg.solve(v, a))
        return round(-0.5 * (chi + np.linalg.slogdet(2 * np.pi * v)[1]), 2), round(chi, 1), int(k.sum())

    g = G[h]
    res = {"job": job, "chi2_train": round(2 * r.cost, 1), "score": {"all": score(np.ones(h.sum(), bool)), **{q: score(g == q) for q in dict.fromkeys(g)}},
           "hidden_ppm": (mean * 1e6).round().tolist(), "sd_ppm": (np.sqrt(np.diag(V)) * 1e6).round().tolist(), "wl": O["wl"][h].round(3).tolist(),
           "p": {k: round(float(v), 3) for k, v in p.items()}, "evals": n_eval[0], "min": round((time.time() - t0) / 60, 1)}  # fmt: skip
    if job["cs2"]:
        i = list(f.free).index("CS2")
        res["amount"] = [round(float(p["CS2"]), 2), round(float(np.sqrt(S[i, i]) * (f.hi - f.lo)[i]), 2)]
    return res


if __name__ == "__main__":
    jobs = [json.loads(x) for x in sys.stdin if x.strip()]
    with Pool(PROCESSES, maxtasksperchild=4) as pool:
        for r in pool.imap_unordered(one, jobs):
            with OUT.open("a") as f:
                f.write(json.dumps(r) + "\n")
    print("HIDE DONE", flush=True)
