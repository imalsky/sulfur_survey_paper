"""Shift of each run's posterior when unocculted spots or faculae are added, by reweighting its picked rows.

    python spots.py NAME [NAME ...]      after spectra.py; writes runs/<NAME>/spots.json and prints a table

Row i has the binned depth mu and d mu / d lnR0. With a covering fraction f_v per visit and one temperature T_het, the
depth is eps(f_v, T_het) mu (Rackham et al. 2018 eq. 1, PHOENIX BT-Settl band means). At fixed chemistry, T-P and cloud
the likelihood is integrated over lnR0 (which must move when f does) and over the group offsets (normal, times the mass
inside +-600 ppm), then over f_v and T_het on a grid. A row's weight under spots is that integral over the same integral
at f = 0. Shifts are in posterior standard deviations, with bootstrap errors.
"""
import json
import sys
from pathlib import Path

import numpy as np
from retrieval_framework import stellar
from scipy.special import log_ndtr, logsumexp

HERE = Path(__file__).resolve().parent
OFF = 600e-6  # half width of the offset prior
# Rackham+2019 Table 4, percent: spots-only mean and +1 sigma; spots+faculae: spot mean, +1 sigma, facula mean, +1 sigma
COVER = {
    "F5": (0.1, 0.2, 0.1, 0.3, 1, 3), "F7": (0.1, 0.2, 0.2, 0.4, 2, 4), "F9": (0.2, 0.5, 0.5, 1.1, 5, 11),
    "G0": (0.3, 0.8, 0.9, 1.6, 8, 14), "G8": (1.0, 2.7, 2.4, 4.3, 20, 30), "K1": (1.7, 5.0, 3.0, 5.5, 24, 36),
    "K2": (1.7, 4.6, 3.5, 7.1, 26, 40), "K4": (1.4, 4.0, 3.3, 6.2, 26, 39), "K6": (1.4, 4.1, 3.5, 5.8, 27, 37),
    "K7": (2.1, 5.5, 3.6, 6.9, 27, 40),
}
HOSTS = {  # Teff (K), log g, spectral type (GJ 3470, an M1.5 star, takes the coolest row)
    "wasp96b": (5540.0, 4.42, "G8"), "hd189733b": (5052.0, 4.49, "K2"), "wasp15b": (6300.0, 4.35, "F7"),
    "hatp26b": (5079.0, 4.56, "K1"), "wasp39b": (5485.0, 4.453, "G8"), "hatp12b": (4650.0, 4.61, "K4"),
    "toi1130b": (4360.0, 4.55, "K7"), "wasp166b": (6050.0, 4.34, "F9"), "hatp30b": (6304.0, 4.36, "F7"),
    "ngts2b": (6478.0, 4.197, "F5"), "hd209458b": (6091.0, 4.45, "G0"), "hatp1b": (5980.0, 4.36, "G0"),
    "wasp80b": (4143.0, 4.66, "K7"), "wasp107b": (4425.0, 4.63, "K6"), "gj3470b": (3600.0, 4.70, "K7"),
}
VISITS = {"NRS1": "G395H", "NRS2": "G395H"}  # both detectors are one visit; every other group is its own
PAPER = {  # (label, f per group or one number, T_het)
    "wasp96b": [("Radica+2026: 5 %, 3900 K", 0.05, 3900.0)],
    "hd189733b": [("Fu+2024: 1.6 % / 4.3 %, 4250 K", {"F322W2": 0.016, "F444W": 0.043}, 4250.0)],
}
PAR = {"O/H": "lnZ", "C/O": "c_o", "S/O": "s_o", "Kzz": "lnKzz", "Tirr": "Tirr"}
F_FREE = np.array([0, 0.005, 0.01, 0.02, 0.03, 0.045, 0.06, 0.08, 0.1, 0.13, 0.16, 0.2, 0.25, 0.3, 0.4, 0.5])


def bin_log_s(grid, obs, logg):
    """ln of the band-mean stellar flux on each bin's own edges, [nT, nbin]."""
    return np.stack([stellar.band_log_flux(grid, 1.0e4 / np.array([a, b]), logg)[:, 0] for a, b in zip(obs["wl_lo"], obs["wl_hi"])], 1)


def eps_of(f, t_het, t_phot, grid, log_s):
    """The transit light source factor per bin; f may have leading axes."""
    at = lambda t: np.array([np.interp(t, grid.teff_k, c) for c in log_s.T])  # noqa: E731
    return 1.0 / (1.0 - np.asarray(f)[..., None] * (1.0 - np.exp(at(t_het) - at(t_phot))))


class Run:
    """A run's rows, bins and the pieces of its Gaussian likelihood."""

    def __init__(self, name):
        run = HERE / "runs" / name
        self.name, self.key = name, name.split("_")[0]
        s, r, o = np.load(run / "spectra.npz"), np.load(run / "rows.npz"), np.load(run / "observations.npz")
        n = len(s["mu"])
        self.mu, self.h = s["mu"], s["dmu"] - 2.0 * s["mu"]  # depth = e^{2x} (mu + x h): the grey part exactly
        src = s if "theta" in s.files else r  # an unfinished run's rows have no theta of their own
        self.th, self.names, self.iw = src["theta"][:n], [str(k) for k in src["names"]], r["iw"][:n] / r["iw"][:n].sum()
        self.obs = {k: o[k] for k in o.files}
        self.d, self.sig, self.g = o["depth"], o["sigma"], o["group"].astype(str)
        self.groups = list(dict.fromkeys(self.g))
        cfg = json.loads((run / "config.nas.json").read_text())
        self.ref = cfg["offset_reference"]
        self.visits = [VISITS.get(g, g) for g in self.groups]
        self.check = float(np.abs(s["dlogl_check"]).max())

    def group_terms(self, g, eps, x0):
        """Residual and lnR0-tangent moments of one group at eps [..., nbin] and x0 [...], offset projected out."""
        q = self.g == g
        w = 1.0 / self.sig[q] ** 2
        e = np.exp(2.0 * x0)[..., None] * eps
        m = e * (self.mu[..., q] + x0[..., None] * self.h[..., q])
        t = 2.0 * m + e * self.h[..., q]
        r = self.d[q] - m
        rr, rt, tt = (r * r * w).sum(-1), (r * t * w).sum(-1), (t * t * w).sum(-1)
        if g == self.ref:
            return rr, rt, tt, None
        big_w = w.sum()
        a, b = (r * w).sum(-1) / big_w, (t * w).sum(-1) / big_w
        return rr - big_w * a * a, rt - big_w * a * b, tt - big_w * b * b, (a, b, big_w)

    def log_l(self, terms):
        """ln of the likelihood integrated over lnR0 and the offsets, from the groups' terms (constants dropped)."""
        rr, rt, tt = (sum(t[k] for t in terms) for k in range(3))
        dx = rt / tt
        out = -0.5 * (rr - rt * dx) - 0.5 * np.log(tt)
        for *_, off in terms:
            if off is not None:
                o, s = off[0] - dx * off[1], np.sqrt(1.0 / off[2])
                hi, lo = log_ndtr((OFF - o) / s), log_ndtr((-OFF - o) / s)
                out = out + hi + np.log1p(-np.exp(np.minimum(lo - hi, -1e-12)))
        return out

    def fixed(self, eps):
        """log_l for one eps per bin [nbin]."""
        q = self.g == self.ref
        x0 = np.full(len(self.mu), -0.5 * np.log(np.average(eps[q], weights=1.0 / self.sig[q] ** 2)))
        return self.log_l([self.group_terms(g, eps[self.g == g], x0) for g in self.groups])

    def grid_f(self, f, log_pf, t_het, t_phot, grid, log_s):
        """log_l integrated over one f per visit, and the log posterior mass over the reference visit's f, at one T."""
        eps = eps_of(f, t_het, t_phot, grid, log_s)  # [nf, nbin]
        q = self.g == self.ref
        x0 = -0.5 * np.log((eps[:, q] / self.sig[q] ** 2).sum(1) / (1.0 / self.sig[q] ** 2).sum())
        ref_visit = self.visits[self.groups.index(self.ref)]
        others = [v for v in dict.fromkeys(self.visits) if v != ref_visit]
        res = []
        for i, x in enumerate(x0):  # the reference visit's f sets x0
            x = np.full(len(self.mu), x)
            base = [self.group_terms(g, eps[i][self.g == g], x) for g, v in zip(self.groups, self.visits) if v == ref_visit]
            stack, lp = [base], [log_pf[i]]
            for v in others:
                per_f = [[self.group_terms(g, eps[j][self.g == g], x) for g, u in zip(self.groups, self.visits) if u == v] for j in range(len(f))]
                stack = [s + p for s in stack for p in per_f]
                lp = [a + b for a in lp for b in log_pf]
            res.append(logsumexp(np.stack([self.log_l(s) for s in stack]) + np.array(lp)[:, None], axis=0))
        res = np.stack(res)
        return logsumexp(res, axis=0), res


def trapz_log_weights(x, log_p):
    """ln of trapezoid weights times a density on nodes x, normalised to 1."""
    w = np.zeros(len(x))
    w[1:] += np.diff(x) / 2
    w[:-1] += np.diff(x) / 2
    lw = np.log(w) + log_p
    return lw - logsumexp(lw)


def shifts(run, dlnl, rng):
    """Mean shift and its bootstrap error in sigma, sd ratio, effective sample and ln B, for weights iw exp(dlnl)."""
    lw = np.log(run.iw) + dlnl
    lnb = float(logsumexp(lw))
    w = np.exp(lw - lnb)
    out = {"lnB": lnb, "ess": float(1 / (w**2).sum()), "ess0": float(1 / (run.iw**2).sum())}
    n = len(w)
    boot = rng.integers(0, n, (300, n))
    for lab, k in PAR.items():
        x = run.th[:, run.names.index(k)]
        m0 = run.iw @ x
        sd = np.sqrt(run.iw @ (x - m0) ** 2)
        b = [(w[j] @ x[j]) / w[j].sum() - (run.iw[j] @ x[j]) / run.iw[j].sum() for j in boot]
        out[lab] = [float((w @ x - m0) / sd), float(np.std(b) / sd), float(np.sqrt(w @ (x - w @ x) ** 2) / sd)]
    return out


def main():
    """Run every spot case for every named run."""
    grid = stellar.load_grid(stellar.grid_path())
    for name in sys.argv[1:]:
        run, rng = Run(name), np.random.default_rng(0)
        teff, logg, sptype = HOSTS[run.key]
        f_mean, f_up, fs, fs_up, ff, ff_up = (0.01 * v for v in COVER[sptype])
        log_s = bin_log_s(grid, run.obs, logg)
        base = run.fixed(np.ones(len(run.d)))
        t_spot, t_fac, res = 0.418 * teff + 1620.0, teff + 100.0, {}  # Rackham+2019 eq. 1 and Section 2.1
        cases = [("typical spots", f_mean, t_spot, 0.0), ("spots, +1 sigma", f_up, t_spot, 0.0),
                 ("typical spots + faculae", fs, t_spot, ff), ("spots + faculae, +1 sigma", fs_up, t_spot, ff_up),
                 *[(*c, 0.0) for c in PAPER.get(run.key, [])]]
        at = {t: np.array([np.interp(t, grid.teff_k, c) for c in log_s.T]) for t in {teff, t_fac, *(c[2] for c in cases)}}
        for lab, f, t, fac in cases:
            fb = np.array([f[g] for g in run.g]) if isinstance(f, dict) else np.full(len(run.d), f)
            dark = fb * (1.0 - np.exp(at[t] - at[teff])) + fac * (1.0 - np.exp(at[t_fac] - at[teff]))
            res[lab] = shifts(run, run.fixed(1.0 / (1.0 - dark)) - base, rng)
        f = F_FREE if len(set(run.visits)) < 3 else F_FREE[[0, 2, 4, 6, 8, 11, 13, 15]]
        temps = np.linspace(max(0.5 * teff, grid.teff_k[0]), 1.2 * teff, 15)
        for lab, lp, ts in (("free: f 0-50 %, T 0.5-1.2 Teff", np.zeros(len(f)), temps),
                            ("informed: half-normal at the +1 sigma cover", None, [t_spot])):
            fn = f
            if lp is None:  # nodes on the prior's own scale
                fn = f_up * np.linspace(0, 4, 9)
                lp = -0.5 * (fn / f_up) ** 2
            lpf = trapz_log_weights(fn, lp)
            per_t, per_f = zip(*[run.grid_f(fn, lpf, t, teff, grid, log_s) for t in ts])
            per_t = np.stack(per_t) - base - np.log(len(ts))
            res[lab] = shifts(run, logsumexp(per_t, axis=0), rng)
            wt = np.log(run.iw)
            pt = np.exp(logsumexp(per_t + wt, axis=1) - logsumexp(per_t + wt))
            pf = logsumexp(np.stack(per_f) - base + wt, axis=(0, 2))
            pf = np.exp(pf - logsumexp(pf))
            res[lab] |= {"T_mean": float(pt @ np.array(ts)), "p_T": pt.tolist(), "T": list(map(float, ts)), "f": fn.tolist(), "p_f_ref": pf.tolist()}
        (HERE / "runs" / name / "spots.json").write_text(json.dumps(res, indent=1))
        print(f"\n{name}: groups {run.groups}, visits {sorted(set(run.visits))}, check on log L {run.check:.3f}, rows {len(run.mu)}")
        for lab, v in res.items():
            print(f"  {lab:46s} ln B {v['lnB']:+6.2f}  ESS {v['ess']:5.0f}/{v['ess0']:.0f}  "
                  + "  ".join(f"{k} {v[k][0]:+.2f}+-{v[k][1]:.2f} (x{v[k][2]:.2f})" for k in PAR))
            if "f" in v:
                c = np.cumsum(v["p_f_ref"])
                print(f"      f (reference visit) median {np.interp(0.5, c, v['f']):.3f}, 84 % {np.interp(0.84, c, v['f']):.3f}; T mean {v['T_mean']:.0f} K")


if __name__ == "__main__":
    main()
