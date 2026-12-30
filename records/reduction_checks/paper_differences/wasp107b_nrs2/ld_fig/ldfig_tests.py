"""WASP-107b G395H: tests 2-5 of the free-LD account on Sing et al. 2024's own fitted q1, q2 (digitised.csv, ED Fig. 3).

Fits (production light curves, our orbit, production clip, c0 + c1, least squares, as fingerprint.py):
fixed_prod (production LD), sing_recipe (Stagger mu_min 0 plus their offsets), free (q1, q2 in 0-1), their_q (LD fixed
at the digitised q per bin) and NPERT copies of their_q with the digitisation error drawn again.
Test 2: their q against our free q per bin. Test 3: corr(high-passed published depth, their q - line) against the
same statistic from our light curves with depth fixed or free. Test 4: their_q fit scored against Sing. Test 5:
corr(Sing - fixed, free - fixed) and its nulls. Also the error ratio by wavelength within each detector.
usage: ldfig_tests.py NPROC
Writes ldfig_tests.log and fits_<det>.csv beside it.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl  # noqa: E402

fl.NPROC = int(sys.argv[1])
HERE = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/ld_fig"
REF = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/WASP-107b"
SIG = {"q1": 0.0005, "q2": 0.0011}  # digitisation error per clear bin (about 0.5 px; see findings.md)
NPERT, NBOOT, NNULL = 4, 2000, 2000
rng = np.random.default_rng(20261222)
dig = pd.read_csv(f"{HERE}/digitised.csv")
ld = pd.read_csv(fl.LOGS / "ld_coeffs.csv")
lines = []


def say(s):
    print(s, flush=True)
    lines.append(s)


def hp(y, n=15):
    return y - pd.Series(y).rolling(n, center=True, min_periods=1).median().to_numpy()


def mcorr(y, X):
    """Multiple correlation of y on the columns of X (with intercept)."""
    A = np.column_stack([X, np.ones(len(y))])
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return np.corrcoef(A @ c, y)[0, 1], c[:-1]


def boot_ci(fn, n, k=NBOOT):
    v = np.array([fn(rng.integers(0, n, n)) for _ in range(k)])
    return np.percentile(v, [2.5, 97.5])


for det in ("nrs1", "nrs2"):
    base = fl.load(det)
    keep = fl.keep_mask(len(base["t"]))
    prod = fl.production(det)
    W = prod.wave.to_numpy()
    dS, eS = fl.reference(det, prod)
    z = pd.read_csv(f"{REF}/G395H_{det.upper()}_Sing.csv")
    idx = np.array([np.flatnonzero(np.abs(z.wave_low - lo) < 1e-5)[0] for lo in prod.wave_low])
    g = dig[dig.det == det].reset_index(drop=True)
    assert np.allclose(g.wave.to_numpy(), z.wave.to_numpy())
    g = g.iloc[idx].reset_index(drop=True)
    qS = g[["q1", "q2"]].to_numpy()
    clear = np.logical_not(g.q1_amb.to_numpy() | g.q2_amb.to_numpy())
    sub = ld[ld.det == det].sort_values("ch")
    assert np.allclose(sub.wave.to_numpy(), W, atol=1e-4)
    line = sub[["sing_mu00_q1", "sing_mu00_q2"]].to_numpy()
    u_sing = sub[["sing_mu00_u1", "sing_mu00_u2"]].to_numpy()
    # an ambiguous bin keeps LD on the line (model plus offset) in the their_q fit and is left out of every statistic
    q_use = np.where(clear[:, None], np.clip(qS, 1e-6, 1), line)
    fits = {
        "fixed_prod": fl.run_case(det, base["ld_quad"], fl.OURS[det], keep, lc=base),
        "sing_recipe": fl.run_case(det, u_sing, fl.OURS[det], keep, lc=base),
        "free": fl.run_case(det, base["ld_quad"], fl.OURS[det], keep, lc=base, free_q=True),
        "their_q": fl.run_case(det, fl.q_to_u(q_use), fl.OURS[det], keep, lc=base),
    }
    for k in range(NPERT):
        qp = q_use + np.where(clear[:, None], rng.normal(0, [SIG["q1"], SIG["q2"]], q_use.shape), 0)
        fits[f"their_q_p{k}"] = fl.run_case(det, fl.q_to_u(np.clip(qp, 1e-6, 1)), fl.OURS[det], keep, lc=base)
    tab = pd.DataFrame({"wave": W, "sing_d": dS, "sing_e": eS, "q1_sing": qS[:, 0], "q2_sing": qS[:, 1], "clear": clear,
                        "q1_line": line[:, 0], "q2_line": line[:, 1]})
    for name, r in fits.items():
        tab[f"{name}_d"] = r.d.to_numpy()
        tab[f"{name}_e"] = (2 * r.rp * r.rp_err * 1e6).to_numpy()
    tab["free_q1"], tab["free_q2"] = fits["free"].q1.to_numpy(), fits["free"].q2.to_numpy()
    tab.to_csv(f"{HERE}/fits_{det}.csv.tmp", index=False)
    os.replace(f"{HERE}/fits_{det}.csv.tmp", f"{HERE}/fits_{det}.csv")

    c = clear
    n = int(c.sum())
    qF = tab[["free_q1", "free_q2"]].to_numpy()
    say(f"== {det}: {len(W)} channels, {n} with both q clear")
    # ---- test 2
    for j, q in enumerate(("q1", "q2")):
        a, b = qS[c, j], qF[c, j]
        say(f"T2 {det} {q}: Sing median {np.median(a):.3f} (line {np.median(line[c, j]):.3f}), ours free median {np.median(b):.3f}; "
            f"corr {np.corrcoef(a, b)[0, 1]:+.3f}, high-pass corr {np.corrcoef(hp(qS[:, j])[c], hp(qF[:, j])[c])[0, 1]:+.3f}; "
            f"median(ours - Sing) {np.median(b - a):+.3f}, rms {np.std(b - a):.3f}; Sing scatter about line {np.std(a - line[c, j]):.3f}, "
            f"ours {np.std(b - line[c, j]):.3f}; at a bound (<0.01 or >0.99): Sing {np.mean((a < 0.01) | (a > 0.99)):.2f}, ours {np.mean((b < 0.01) | (b > 0.99)):.2f}")
    # ---- test 3
    y_pub = hp(dS)
    dqS = qS - line
    dqF = qF - line
    noise = rng.normal(0, [SIG["q1"], SIG["q2"]], dqF.shape)

    def t3(y, dq, sel):
        r1 = np.corrcoef(y[sel], dq[sel, 0])[0, 1]
        r2 = np.corrcoef(y[sel], dq[sel, 1])[0, 1]
        R, coef = mcorr(y[sel], dq[sel])
        return r1, r2, R, coef

    ii = np.flatnonzero(c)
    for lab, y, dq in (("published depth vs Sing q", y_pub, dqS),
                       ("our FIXED (sing_recipe) depth vs our free q", hp(tab.sing_recipe_d.to_numpy()), dqF + noise),
                       ("our FIXED (prod LD) depth vs our free q", hp(tab.fixed_prod_d.to_numpy()), dqF + noise),
                       ("our FREE depth vs our free q", hp(tab.free_d.to_numpy()), dqF + noise),
                       ("published depth vs our free q", y_pub, dqF + noise),
                       ("our FREE depth vs Sing q", hp(tab.free_d.to_numpy()), dqS)):
        r1, r2, R, coef = t3(y, dq, c)
        ci1 = boot_ci(lambda s: np.corrcoef(y[ii[s]], dq[ii[s], 0])[0, 1], n)
        ci2 = boot_ci(lambda s: np.corrcoef(y[ii[s]], dq[ii[s], 1])[0, 1], n)
        ciR = boot_ci(lambda s: mcorr(y[ii[s]], dq[ii[s]])[0], n)
        say(f"T3 {det} {lab}: corr with dq1 {r1:+.3f} [{ci1[0]:+.2f},{ci1[1]:+.2f}], dq2 {r2:+.3f} [{ci2[0]:+.2f},{ci2[1]:+.2f}], "
            f"multiple R {R:.3f} [{ciR[0]:.2f},{ciR[1]:.2f}], coefs dq1 {coef[0]:+.0f} dq2 {coef[1]:+.0f} ppm per unit q")
    # ---- test 4
    for name in ["fixed_prod", "sing_recipe", "free", "their_q"] + [f"their_q_p{k}" for k in range(NPERT)]:
        dd, ee = tab[f"{name}_d"].to_numpy(), tab[f"{name}_e"].to_numpy()
        for sl, sel in (("all", np.ones(len(W), bool)), ("clear", c)):
            b = fl.bar(W[sel], dd[sel], ee[sel], dS[sel], eS[sel])
            say(f"T4 {det} {name:12s} [{sl:5s}] slope vs Sing {b['slope']:+7.1f} ({b['n_sigma']:.2f} sigma), err ratio {np.median(ee[sel] / eS[sel]):.3f}, "
                f"high-pass corr {np.corrcoef(hp(dd)[sel], hp(dS)[sel])[0, 1]:.3f}, rms {np.std(dd[sel] - b['offset'] - dS[sel]):.1f}")
    # ---- test 5: corr(Sing - fixed, free - fixed) and nulls
    F = tab.fixed_prod_d.to_numpy()
    fr = tab.free_d.to_numpy()
    obs = np.corrcoef(dS - F, fr - F)[0, 1]
    smooth = F - hp(F)
    # null A: Sing = smooth of our fixed-LD spectrum + independent Gaussian noise of Sing's errors
    nullA = np.array([np.corrcoef(smooth + rng.normal(0, eS) - F, fr - F)[0, 1] for _ in range(NNULL)])
    # null B: Sing = our fixed-LD depths + independent noise (no shared smooth term)
    nullB = np.array([np.corrcoef(F + rng.normal(0, eS) - F, fr - F)[0, 1] for _ in range(NNULL)])
    obs_t = np.corrcoef(dS - F, tab.their_q_d.to_numpy() - F)[0, 1]
    say(f"T5 {det}: corr(Sing - fixed, free - fixed) observed {obs:+.3f}; null A (smooth(fixed) + indep. noise of Sing's errors) "
        f"{nullA.mean():+.3f} +- {nullA.std():.3f} (p of >= obs {np.mean(nullA >= obs):.4f}); null B (fixed + indep. noise) "
        f"{nullB.mean():+.3f} +- {nullB.std():.3f}; corr(Sing - fixed, their_q - fixed) {obs_t:+.3f}")
    # ---- error ratio by wavelength
    qs = np.array_split(np.arange(len(W)), 4)
    for name in ("fixed_prod", "free", "their_q"):
        ee = tab[f"{name}_e"].to_numpy()
        say(f"ERR {det} {name:10s} " + "  ".join(f"{W[s[0]]:.2f}-{W[s[-1]]:.2f}: {np.median(ee[s] / eS[s]):.3f}" for s in qs))
    with open(f"{HERE}/ldfig_tests.log.tmp", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    os.replace(f"{HERE}/ldfig_tests.log.tmp", f"{HERE}/ldfig_tests.log")
