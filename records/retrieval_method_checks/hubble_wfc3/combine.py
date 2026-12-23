"""Shift and width of each posterior when the Tsiaras et al. 2018 WFC3 spectrum is added with a free offset (+-600 ppm).

lnR0 and all offsets are integrated over (spots.Run). Reported: effective rows before and after, the Pareto shape k of
the largest weight ratios, chi-square of the WFC3 bins, the result from half the pull (errors x sqrt 2) as a check on
the trend, and the mean width change for Hubble data simulated from the posterior (simulations that keep over 50
effective rows). Run in vulcan-retrieval scratch/hubble_test after pick.py, pick_hd209458b.py and spectra.sh.
"""

import sys
from pathlib import Path
import numpy as np
from scipy.stats import genpareto

D = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
W = D.parent / "hubble_test"
sys.path.insert(0, str(D))
import hfit
import spots as S

PAR = {k: v for k, v in S.PAR.items() if k != "Tirr"}
rng = np.random.default_rng(0)


def quant(w, x, q=(0.16, 0.5, 0.84)):
    """Return weighted quantiles."""
    o = np.argsort(x)
    return np.interp(q, np.cumsum(w[o]) - 0.5 * w[o], x[o])


def kshape(lr):
    """Return the Pareto shape of the largest weight ratios."""
    r = np.sort(np.exp(lr - lr.max()))[::-1]
    m = int(min(0.2 * len(r), 3 * np.sqrt(len(r))))
    return float(genpareto.fit(r[:m] - r[m], floc=0)[0])


for key in sys.argv[1:]:
    z, a = np.load(W / "out" / f"{key}_pick.npz"), np.load(W / "out" / f"{key}_wfc3.npz")
    t = np.loadtxt(W / "t18/spectra" / f"spectra__{key}_low.txt")
    run = S.Run.__new__(S.Run)
    names = [str(k) for k in z["names"]]
    n, pm = len(a["dmu"]), a["perm"]
    mu, th, z = a["mu"], z["th"][pm], {k: (z[k][pm] if k in ("mu", "h", "iw") else z[k]) for k in z.files if k != "Y"}
    # h = d depth / d lnR0 - 2 depth from a quadratic fit on the rows with an exact one, tested on the half left out
    f = np.column_stack([th, mu.mean(1), mu @ np.linalg.svd(mu[:n] - mu[:n].mean(0), full_matrices=False)[2][:4].T])
    f = np.clip((f - f[:n].mean(0)) / (f[:n].std(0) + 1e-30), -4, 4)
    f = np.column_stack([np.ones(len(f)), f, f**2])
    h_true = a["dmu"] - 2 * mu[:n]
    fit = lambda k: np.linalg.solve(f[k].T @ f[k] + 1e-3 * np.eye(f.shape[1]), f[k].T @ h_true[k])
    test = f[n // 2 : n] @ fit(slice(0, n // 2)) - h_true[n // 2 :]
    h = f @ fit(slice(0, n))
    h[:n] = h_true
    print(
        f"\n{key}: rows {len(mu)}; error of the fitted derivative {test.std() * 1e6:.1f} ppm rms "
        f"(spread {h_true.std() * 1e6:.0f})"
    )
    ok = np.isfinite(mu).all(1)
    g = np.r_[z["g"].astype(str), np.full(len(t), "WFC3")]
    run.mu, run.h = np.hstack([z["mu"], mu])[ok], np.hstack([z["h"], h])[ok]
    run.g, run.ref = g, str(z["ref"])
    run.d = np.r_[z["d"], t[:, 1]]
    old_groups = list(dict.fromkeys(z["g"].astype(str)))
    iw, th = z["iw"][ok] / z["iw"][ok].sum(), th[ok]
    res = {}
    for label, f in (("full", 1.0), ("half pull", 2**0.5)):
        run.sig = np.r_[z["sig"], t[:, 2] * f]
        run.groups = old_groups
        l0, *_ = hfit.conditional(run)
        run.groups = [*old_groups, "WFC3"]
        l1, dx, sd, terms = hfit.conditional(run)
        lr = np.where(np.isfinite(l1 - l0), l1 - l0, -np.inf)
        w = iw * np.exp(lr - lr.max())
        w /= w.sum()
        ess0, ess = 1 / (iw**2).sum(), 1 / (w**2).sum()
        c = []
        for lab, k in PAR.items():
            x = th[:, names.index(k)]
            m0, m1 = iw @ x, w @ x
            s0 = np.sqrt(iw @ (x - m0) ** 2)
            b = rng.integers(0, len(w), (300, len(w)))
            es = np.std([(w[i] @ x[i]) / w[i].sum() - (iw[i] @ x[i]) / iw[i].sum() for i in b]) / s0
            q0, q1 = quant(iw, x), quant(w, x)
            c.append(f"{lab} {(m1 - m0) / s0:+.2f}+-{es:.2f} width x{(q1[2] - q1[0]) / (q0[2] - q0[0]):.2f}")
            res[lab] = (q0, q1)
        r2 = np.sort(w)[::-1]
        i = int(np.argmax(np.where(w > 0, l1, -np.inf)))
        T = terms[-1]
        off = (T[3][0] - dx * T[3][1]) * 1e6
        # chi-square of the WFC3 bins alone at each row, offset free, and of a flat line
        chi = T[0] - 2 * dx * T[1] + dx**2 * T[2]
        if f == 1.0:
            chi0 = iw @ chi
        e2 = 1 / run.sig[g == "WFC3"] ** 2
        dd = t[:, 1]
        flat = ((dd - (dd @ e2) / e2.sum()) ** 2 * e2).sum()
        print(
            f"  {label:10s} ESS {ess0:.0f} -> {ess:.0f}, k {kshape(lr[np.isfinite(lr)]):.2f}; "
            f"WFC3 chi2 for {len(t)} bins: before {iw @ chi:.1f}, after {w @ chi:.1f}, "
            f"best row {chi[i]:.1f}, top weight {r2[0]:.2f}, flat {flat:.1f}; offset {w @ off:+.0f} ppm"
        )
        print("     " + "; ".join(c))
        if f == 1.0:
            sun = {
                "O/H": lambda v: 10 * np.exp(v),
                "C/O": lambda v: 0.549 * np.exp(v),
                "S/O": np.exp,
                "Kzz": lambda v: 9 + v / np.log(10),
            }
            print(
                "     "
                + "; ".join(
                    f"{k}: {sun[k](res[k][0]).round(2).tolist()} -> {sun[k](res[k][1]).round(2).tolist()}" for k in PAR
                )
            )
    # ---- expected gain: Hubble data simulated from posterior rows with the published errors
    run.sig = np.r_[z["sig"], t[:, 2]]
    q = g == "WFC3"
    lr_sim, wid, chi_sim = [], [], []
    for i in rng.choice(len(iw), 200, p=iw):
        run.d = np.r_[z["d"], run.mu[i, q] + rng.normal(size=len(t)) * t[:, 2]]
        run.groups = [*old_groups, "WFC3"]
        l1, dx, _, terms = hfit.conditional(run)
        lr = np.where(np.isfinite(l1 - l0), l1 - l0, -np.inf)
        w = iw * np.exp(lr - lr.max())
        w /= w.sum()
        T = terms[-1]
        chi_sim.append(iw @ (T[0] - 2 * dx * T[1] + dx**2 * T[2]))
        if 1 / (w**2).sum() > 50:
            wid.append([np.ptp(quant(w, th[:, names.index(k)])) / np.ptp(res[lab][0]) for lab, k in PAR.items()])
    wid = np.percentile(wid, [50, 16, 84], axis=0).round(2)
    print(
        "     simulated Hubble data, width ratio median [16, 84]: "
        + "; ".join(f"{k} x{wid[0, i]} [{wid[1, i]}, {wid[2, i]}]" for i, k in enumerate(PAR))
    )
    print(
        f"     share of simulations whose mean chi-square before is above the real one: "
        f"{np.mean(np.array(chi_sim) > chi0):.3f}"
    )
