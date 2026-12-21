"""HD 209458b NIRCam (F444W, F322W2), second pass.
Per bin k of the second reduction's grid (Zenodo 22896242):
  - depths of ours and theirs, same recipe, linear and quadratic baselines (lib.fit_channel);
  - kappa_k: regression of r = ours/theirs on [1, t, t^2, (1 - tr_k)/dep_k], tr_k the batman transit of bin k (our orbit,
    our coefficients, theirs' depth); kappa_k = -beta/a is the fractional depth change of ours vs theirs, with its
    least-squares error from the residual scatter;
  - white: the same on the summed flux, with the error from the residual scatter (common-mode noise included);
  - between-bin correlation of the ratio residuals;
  - kappa_k against two forms: A / F_k (a constant additive flux per column, F_k our electrons per column) and B
    (a constant fractional scaling); amplitudes, chi2 of each.
usage: hd209_kappa.py NPROC
"""
import multiprocessing
import sys

import batman
import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/shared_shift")
import hd209_flux as H  # noqa: E402
import lib as L  # noqa: E402

OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/shared_shift"


def job(a):
    t, f, e, m, orb, u, clip, quad = a
    d, de, _, _ = L.fit_channel(t, f, e, m, orb, u, clip=clip, quad=quad)
    return d, de


def transit(t, orb, u, depth):
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = orb["t0"], orb["per"], orb["a"], orb["inc"], 0.0, 90.0
    q.rp, q.limb_dark, q.u = np.sqrt(depth), "quadratic", list(u)
    return batman.TransitModel(q, t).light_curve(q)


def kappa(t, r, tr, good, quad=True):
    """r = a + b x + c x^2 + beta (1 - tr)/max(1 - tr); returns -beta/a, error, residuals (NaN where not used)."""
    s = 1 - tr
    s = s / s.max()
    g = good & np.isfinite(r)
    x = t - t[g].mean()
    for _ in range(3):
        X = np.column_stack([np.ones(g.sum()), x[g]] + ([x[g] ** 2] if quad else []) + [s[g]])
        beta, *_ = np.linalg.lstsq(X, r[g], rcond=None)
        res = r[g] - X @ beta
        keep = np.abs(res) < 5 * 1.4826 * np.median(np.abs(res))
        gi = np.where(g)[0]
        g = g.copy()
        g[gi[~keep]] = False
    X = np.column_stack([np.ones(g.sum()), x[g]] + ([x[g] ** 2] if quad else []) + [s[g]])
    beta, *_ = np.linalg.lstsq(X, r[g], rcond=None)
    res = r[g] - X @ beta
    cov = np.linalg.inv(X.T @ X) * np.var(res, ddof=X.shape[1])
    full = np.full(t.size, np.nan)
    full[g] = res
    return -beta[-1] / beta[0], np.sqrt(cov[-1, -1]) / beta[0], full


def forms(kap, ekap, F):
    """Weighted fits of kappa = A/F and kappa = B; returns (A, eA, chi2A), (B, eB, chi2B)."""
    w = 1 / ekap**2
    out = []
    for x in (1 / F, np.ones_like(F)):
        a = np.sum(w * x * kap) / np.sum(w * x * x)
        ea = 1 / np.sqrt(np.sum(w * x * x))
        out.append((a, ea, np.sum(w * (kap - a * x) ** 2)))
    return out


def main():
    nproc = int(sys.argv[1])
    rows = []
    for filt, c in H.CASES.items():
        v = L.our_visit(f"HD209458b_{filt}", "nrcalong")
        with h5py.File(c["theirs"]) as h:
            tt = h["time"][()].astype(float)
            tf, te = h[c["key"]][()].astype(float), h["err"][()].astype(float)
            tmask = np.logical_not(h["nan_mask"][()].astype(bool))
            lo, hi = h["wave_low"][()].astype(float), h["wave_hi"][()].astype(float)
        with h5py.File(c["spec"]) as h:
            om = h["optmask"][()] != 0
            w = h["wave_1d"][()]
            opt = H.binmean(h["optspec"][()].astype(float), om, w, lo, hi)
            oe = np.where(om, np.nan, h["opterr"][()].astype(float))
            oerr = np.array([np.sqrt(np.nansum(oe[:, (w >= a) & (w < b)] ** 2, axis=1))
                             / np.maximum(1, np.sum(~om[:, (w >= a) & (w < b)], axis=1)) for a, b in zip(lo, hi)])
        n = len(lo)
        mid = 0.5 * (lo + hi)
        u = np.column_stack([np.interp(mid, v["wave"], v["ld"][:, k]) for k in (0, 1)])
        clip = v["clip"]
        bad_o = np.array([H.clip5(f) for f in opt])
        bad_t = tmask | np.array([H.clip5(f) for f in tf])
        res = {}
        with multiprocessing.Pool(nproc) as pool:
            for quad in (False, True):
                for who, (f, e, m) in {"ours": (opt, oerr, bad_o), "theirs": (tf, te, bad_t)}.items():
                    res[(who, quad)] = np.array(pool.map(job, [(tt, f[k], e[k], m[k], v["orbit"], u[k], clip, quad)
                                                               for k in range(n)]))
        good0 = np.ones(tt.size, bool)
        for a, b in clip:
            good0[a:b] = False
        kap, ekap, resid = np.zeros(n), np.zeros(n), []
        for k in range(n):
            g = good0 & ~bad_o[k] & ~bad_t[k]
            tr = transit(tt, v["orbit"], u[k], res[("theirs", False)][k, 0])
            kap[k], ekap[k], rr = kappa(tt, opt[k] / tf[k], tr, g)
            resid.append(rr)
        resid = np.array(resid)
        ok = np.all(np.isfinite(resid), axis=0)
        cc = np.corrcoef(resid[:, ok])
        offd = cc[~np.eye(n, dtype=bool)]
        O, T = np.nansum(np.where(bad_o, np.nan, opt), 0), np.nansum(np.where(bad_t, np.nan, tf), 0)
        allgood = good0 & ~bad_o.any(0) & ~bad_t.any(0)
        dW = np.average(res[("theirs", False)][:, 0], weights=1 / res[("theirs", False)][:, 1] ** 2)
        uW = np.average(u, axis=0, weights=np.sum(opt, axis=1))
        kW, ekW, _ = kappa(tt, O / T, transit(tt, v["orbit"], uW, dW), allgood)
        F = np.array([np.nanmedian(opt[k][good0 & ~bad_o[k]]) for k in range(n)])
        dth = res[("theirs", False)][:, 0]
        print(f"== HD 209458b {filt}: {n} bins {lo.min():.3f}-{hi.max():.3f} um, n {tt.size}, clip {clip}")
        for quad in (False, True):
            a, b = res[("ours", quad)], res[("theirs", quad)]
            dd = (a[:, 0] - b[:, 0]) * 1e6
            wg = 1 / (a[:, 1] ** 2 + b[:, 1] ** 2)
            blue = mid < np.median(mid)
            hm = lambda s: np.sum(wg[s] * dd[s]) / np.sum(wg[s])  # noqa: E731
            sl = np.polyfit(mid, dd, 1, w=np.sqrt(wg))
            print(f"  {'quadratic' if quad else 'linear   '} baseline: ours - theirs {hm(np.ones(n, bool)):+.1f} "
                  f"+- {np.std(dd, ddof=1)/np.sqrt(n):.1f} (bin scatter) ppm; blue half {hm(blue):+.1f}, red half "
                  f"{hm(~blue):+.1f}; slope {sl[0]:+.1f} ppm/um")
        print(f"  kappa (ratio regression, quadratic baseline): white {kW*1e3:+.3f} +- {ekW*1e3:.3f} e-3 "
              f"= {kW*dW*1e6:+.1f} +- {ekW*dW*1e6:.1f} ppm; per-bin weighted mean "
              f"{np.average(kap, weights=1/ekap**2)*1e3:+.3f} +- {1/np.sqrt(np.sum(1/ekap**2))*1e3:.3f} e-3 "
              f"(naive, independent bins)")
        print(f"  between-bin correlation of ratio residuals: median {np.median(offd):+.3f} (range {offd.min():+.3f}"
              f" to {offd.max():+.3f})")
        (A, eA, cA), (B, eB, cB) = forms(kap, ekap, F)
        print(f"  kappa_k = A/F_k: A {A:+.1f} +- {eA:.1f} e-/column (chi2 {cA:.1f}); kappa_k = B: B {B*1e3:+.3f} +- "
              f"{eB*1e3:.3f} e-3 (chi2 {cB:.1f}); dof {n-1}; F range {F.min():.0f}-{F.max():.0f}")
        for k in range(n):
            rows.append(dict(filt=filt, wave=mid[k], F_ours=F[k], d_theirs=dth[k] * 1e6,
                             dd_lin=(res[("ours", False)][k, 0] - dth[k]) * 1e6,
                             dd_quad=(res[("ours", True)][k, 0] - res[("theirs", True)][k, 0]) * 1e6,
                             e_dd=np.hypot(res[("ours", False)][k, 1], res[("theirs", False)][k, 1]) * 1e6,
                             kappa=kap[k], e_kappa=ekap[k]))
    pd.DataFrame(rows).to_csv(f"{OUT}/hd209_kappa.csv", index=False)


if __name__ == "__main__":
    main()
