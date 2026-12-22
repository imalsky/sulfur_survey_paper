"""All slope tests with a paired moving-block bootstrap over integrations.

usage: python run_tests.py OUTDIR NBOOT NPROC [GROUP ...]   GROUP in {ramp, param, cpm}

Every variant is fitted on the full data (sample 0) and on NBOOT block-bootstrap samples. A sample is a list of
original integration indices (blocks of BLOCK consecutive integrations drawn with replacement over the 930), the
same for every variant; a variant then drops the indices below its start cut. Per-bin depths go to
OUTDIR/depths_<variant>.npy, shape [NBOOT+1, 25].
"""
import os
import shutil
import subprocess
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work")
import numpy as np

import engine as E
import lcs

BLOCK = 20
NT = 930
MIN_FREE_GB = 40.0
ORB = E.orbit()
LC = {"optspec": lcs.build("optspec"), "stdspec": lcs.build("stdspec")}
LCC = {"optspec": lcs.build("optspec", cascade=True), "stdspec": lcs.build("stdspec", cascade=True)}
U = E.ld_for(LC["optspec"]["wave"])


def home_free_gb():
    out = subprocess.run(["quota", "-s"], capture_output=True, text=True).stdout.split("\n")
    for line in out:
        f = line.split()
        if f and f[0] == "/dev/sda1":
            used, limit = f[1], f[3]
            g = lambda s: float(s.rstrip("GMK*")) / (1024.0 if s.rstrip("*").endswith("M") else 1.0)
            return g(limit) - g(used)
    raise RuntimeError("home quota line not found")


def samples(nboot, seed=1984):
    rng = np.random.default_rng(seed)
    out = [np.arange(NT)]
    starts = np.arange(NT - BLOCK + 1)
    for _ in range(nboot):
        s = np.sort(rng.choice(starts, size=NT // BLOCK + 1, replace=True))
        idx = np.concatenate([np.arange(a, a + BLOCK) for a in s])[:NT]
        out.append(np.sort(idx))
    return out


def norm01(x):
    return (x - x.min()) / (x.max() - x.min())


def variants():
    v = {}
    for ext in ("optspec", "stdspec"):
        for c in (6, 30):
            v[f"R_{ext[:3]}_c{c}"] = ("ramp", ext, c, {})
        for c in (6, 75, 195):
            v[f"P_{ext[:3]}_c{c}"] = ("param", ext, c, {})
    tm = dict(lam=(1e-3, 1e6, 180), regularize_dc=True)  # CASCADe template defaults (data/configuration_templates)
    for c in (5, 10, 40, 75, 120, 195):
        v[f"C_std_c{c}"] = ("cpm", "stdspec", c, tm)
    v["C_opt_c10"] = ("cpm", "optspec", 10, tm)
    v["C_opt_c75"] = ("cpm", "optspec", 75, tm)
    v["Cex_std_c10"] = ("cpm", "stdspec", 10, dict(lam=(1e-9, 1e3, 150), regularize_dc=True))  # example-ini grid
    v["Cnodc_std_c10"] = ("cpm", "stdspec", 10, dict(tm, regularize_dc=False))
    v["Ct1_std_c10"] = ("cpm", "stdspec", 10, dict(tm, torder=1))
    v["Cnofwhm_std_c10"] = ("cpm", "stdspec", 10, dict(tm, nofwhm=True))
    v["Cdp3_std_c10"] = ("cpm", "stdspec", 10, dict(tm, deltapix=3))
    return v


def fit_variant(name, spec, idx, alpha=None):
    kind, ext, cut, opt = spec
    idx = idx[idx >= cut]
    if kind == "ramp":
        L = LC[ext]
        out = []
        for i in range(25):
            k = idx[np.logical_not(L["mask"][i][idx])]
            out.append(E.fit_ramp(L["t"][k], L["flux"][i][k], L["err"][i][k], U[i], ORB))
        return np.array(out), None
    if kind == "param":
        L = LC[ext]
        out = []
        for i in range(25):
            k = idx[np.logical_not(L["mask"][i][idx])]
            t = L["t"][k]
            tn = norm01(L["t"][idx])[np.isin(idx, k)]
            regs = [tn, tn**2, L["pos"][k], L["width"][k]]
            out.append(E.fit_param(t, L["flux"][i][k], L["err"][i][k], U[i], ORB, regs))
        return np.array(out), None
    L = LCC[ext]
    opt = dict(opt)
    torder = opt.pop("torder", 2)
    nofwhm = opt.pop("nofwhm", False)
    full = np.arange(NT)[np.arange(NT) >= cut]
    # CASCADe normalises the additional regressors on the full kept data, then selects the bootstrap indices
    tn, pn, wn = norm01(L["t"][full]), norm01(L["pos"][full]), norm01(L["width"][full])
    pos_in_full = np.searchsorted(full, idx)
    regs = [pn[pos_in_full]] + [(-tn[pos_in_full]) ** o for o in range(1, torder + 1)]
    if not nofwhm:
        regs.append(wn[pos_in_full])
    r = E.cpm(L["t"][idx], L["flux"][:, idx], L["err"][:, idx], L["mask"][:, idx], U, ORB, regs, alpha=alpha, **opt)
    return r["depth"][:25], (r["alpha"], r["dc_alpha"])


def job(args):
    name, spec, isamp, idx, alpha = args
    d, _ = fit_variant(name, spec, idx, None if alpha is None else alpha[0])
    return name, isamp, d


def main():
    outdir, nboot, nproc = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    groups = set(sys.argv[4:]) or {"ramp", "param", "cpm"}
    os.makedirs(outdir, exist_ok=True)
    if home_free_gb() < MIN_FREE_GB:
        raise SystemExit(f"home free {home_free_gb():.1f} GB below {MIN_FREE_GB}")
    S = samples(nboot)
    V = {k: v for k, v in variants().items() if v[0] in groups}
    t0 = time.time()
    # sample 0 of each variant (CPM: also fixes each channel's regularisation, as CASCADe does for its bootstrap)
    alphas, res = {}, {}
    with Pool(nproc) as pool:
        first = pool.map(lambda_first, [(n, V[n]) for n in V])
    for n, d, a in first:
        res[n] = {0: d}
        alphas[n] = a
        msg = "" if a is None else (f" log10 alpha {np.round(np.log10(a[0]), 2).tolist()} dc_alpha {a[1]}")
        print(f"{time.time() - t0:7.0f}s full {n} depth ppm {np.round(d * 1e6).astype(int).tolist()}{msg}", flush=True)
    jobs = [(n, V[n], s, S[s], alphas[n]) for n in V for s in range(1, nboot + 1)]
    with Pool(nproc) as pool:
        for j, (n, s, d) in enumerate(pool.imap_unordered(job, jobs, chunksize=1)):
            res[n][s] = d
            if j % 50 == 0:
                print(f"{time.time() - t0:7.0f}s {j}/{len(jobs)}", flush=True)
                if home_free_gb() < MIN_FREE_GB:
                    pool.terminate()
                    raise SystemExit("home free space below floor")
    for n in V:
        np.save(f"{outdir}/depths_{n}.npy", np.array([res[n][s] for s in range(nboot + 1)]))
    open(f"{outdir}/DONE", "w").write(f"{time.time() - t0:.0f}\n")


def lambda_first(a):
    n, spec = a
    d, al = fit_variant(n, spec, np.arange(NT))
    return n, d, al


if __name__ == "__main__":
    main()
