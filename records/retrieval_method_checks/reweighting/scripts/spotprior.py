"""Posterior shifts of a run under named spot priors, from its cube.npz (spotcube.py).

    python spotprior.py NAME [NAME ...]
"""
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

import spots as S

HERE = Path(__file__).resolve().parent
# cover from the host's own variability amplitude A (Rackham+2019 eq. 2, A = C f^0.5, C = 0.048 +- 0.018), at C - 1 sigma:
# HD 189733 2 % (0.6-3.1 %, Fu+2024 fig. 1), WASP-107 0.4 % (K2), WASP-39 0.17 % (NGTS RMS 0.06 %), HAT-P-12 below 1 %
OWN = {"hd189733b": 0.02, "wasp107b": 0.004, "wasp39b": 0.0017, "hatp12b": 0.01}
VALUE = {"S/O": ("s_o", np.exp), "C/O": ("c_o", lambda v: 0.5493 * np.exp(v)), "O/H": ("lnZ", lambda v: 10 * np.exp(v))}  # x solar, but C/O


def quant(x, w, q=(0.16, 0.5, 0.84)):
    """Return weighted quantiles."""
    o = np.argsort(x)
    return np.interp(q, np.cumsum(w[o]) - w[o] / 2, x[o])


def axis_logw(f, dens):
    """ln of trapezoid weights times a density on nodes, normalised."""
    return S.trapz_log_weights(f, np.log(np.maximum(dens, 1e-300)))


def priors(key, f, visits, temps, teff):
    """Named priors: {label: ln weight [T, f_1, ..., f_nvisit]}, each summing to 1."""
    nv = len(visits)
    hn = lambda s: np.exp(-0.5 * (f / s) ** 2)  # noqa: E731
    cold = temps < teff
    tw = lambda c, s: np.where(cold, np.exp(-0.5 * ((temps - c) / s) ** 2), 0)  # noqa: E731

    def sep(t, *fs):
        out = np.log(np.maximum(t / t.sum(), 1e-300))
        for i, d in enumerate(fs):
            out = out.reshape(*out.shape, 1) + axis_logw(f, d)
        return out - logsumexp(out)

    sig = 0.01 * S.COVER[S.HOSTS[key][2]][1]
    t_r = 0.418 * teff + 1620
    res = {f"typical cover: half-normal {100 * sig:.1f} %, T {t_r:.0f}": sep(tw(t_r, 150), *[hn(sig)] * nv)}
    res["broad: f 0-40 %, any T"] = sep(np.ones(len(temps)), *[np.ones(len(f))] * nv)
    res["broad, spots only"] = sep(cold * 1.0, *[np.ones(len(f))] * nv)
    g = lambda c, s: np.exp(-0.5 * ((f - c) / s) ** 2)  # noqa: E731
    if key in OWN:
        s1 = (OWN[key] / 0.030) ** 2
        res[f"own variability {100 * OWN[key]:.1f} %: half-normal {100 * s1:.1f} %"] = sep(tw(t_r, 150), *[hn(max(s1, 0.004))] * nv)
    if key == "wasp107b":
        res["Krishnamurthy+: 4.74 +-0.36 %, 980 K cooler"] = sep(tw(teff - 980, 60), *[g(0.0474, 0.0036)] * nv)
        res["the same, +-1.5 %, +-150 K"] = sep(tw(teff - 980, 150), *[g(0.0474, 0.015)] * nv)
    if key == "hd189733b":
        t = tw(4250, 250)
        res["Fu+2024 covers 1.6/4.3 % +-0.5, T 4250+-250"] = sep(t, g(0.016, 0.005), g(0.043, 0.005))
        for s0 in (0.02, 0.05):  # the monitored part plus a constant part the photometry cannot see
            a = np.linspace(0, 0.3, 121)
            pa = np.exp(-0.5 * (a / s0) ** 2)
            m = sum(p * np.multiply.outer(g(0.016 + x, 0.006), g(0.043 + x, 0.006)) for x, p in zip(a, pa / pa.sum()))
            lf = np.log(np.maximum(m, 1e-300)) + np.add.outer(axis_logw(f, np.ones(len(f))), axis_logw(f, np.ones(len(f))))
            out = np.log(np.maximum(t / t.sum(), 1e-300))[:, None, None] + lf
            res[f"Fu+2024 plus a constant cover, half-normal {100 * s0:.0f} %"] = out - logsumexp(out)
    return res


def main():
    for name in sys.argv[1:]:
        c = np.load(HERE / "runs" / name / "cube.npz")
        run = S.Run.__new__(S.Run)
        run.th, run.names, run.iw = c["th"], [str(k) for k in c["names"]], c["iw"] / c["iw"].sum()
        L, f, temps, visits = c["logl"].astype(float), c["f"], c["temps"], [str(v) for v in c["visits"]]
        nd = L.ndim - 1
        rng = np.random.default_rng(0)
        print(f"\n{name}: visits {visits}, rows {L.shape[-1]}")
        dcor = np.where(np.isfinite(c["base"] - c["old"]), c["base"] - c["old"], -np.inf)
        cases = {"no spots, corrected": dcor}
        extra = {}
        for lab, lp in priors(name.split("_")[0], f, visits, temps, float(c["teff"])).items():
            cases[lab] = logsumexp(L + lp[..., None], axis=tuple(range(nd))) - c["old"]
            w = np.log(run.iw) + 0
            post = logsumexp(L + lp[..., None] - c["old"] + w, axis=-1)
            post = np.exp(post - logsumexp(post))
            extra[lab] = post
        ref = S.shifts(run, dcor, rng)
        wref = run.iw * np.exp(dcor - ref["lnB"])
        cor = S.Run.__new__(S.Run)
        cor.th, cor.names, cor.iw = run.th, run.names, wref / wref.sum()
        for lab, dl in cases.items():
            v = S.shifts(cor, np.where(np.isfinite(dl), dl, -np.inf) - np.where(np.isfinite(dcor), dcor, 0), rng)
            print(f"  {lab:58s} ln B {v['lnB']:+6.2f} ESS {v['ess']:5.0f}/{v['ess0']:.0f}  "
                  + "  ".join(f"{k} {v[k][0]:+.2f}+-{v[k][1]:.2f} (x{v[k][2]:.2f})" for k in S.PAR))
            w = np.log(run.iw) + np.where(np.isfinite(dl), dl, -np.inf)
            w = np.exp(w - logsumexp(w))
            q = {k: quant(g(cor.th[:, cor.names.index(n)]), w) for k, (n, g) in VALUE.items()}
            print("        " + "; ".join(f"{k} {v[1]:.2f} [{v[0]:.2f}, {v[2]:.2f}]" for k, v in q.items()))
            if lab in extra:
                p = extra[lab]
                m = [f"{v}: {np.sum(p.sum(axis=tuple(j for j in range(nd) if j != i + 1)) * f) * 100:.1f} %" for i, v in enumerate(visits)]
                pt = p.sum(axis=tuple(range(1, nd)))
                print(f"        cover {', '.join(m)}; T mean {pt @ temps:.0f}")


if __name__ == "__main__":
    main()
