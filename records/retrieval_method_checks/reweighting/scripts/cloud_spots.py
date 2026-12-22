"""Spots and a wider cloud-slope prior with the cloud free to respond: posterior shifts from nas/cloud_grid.py's depths.

    python cloud_spots.py NAME [NAME ...]      writes runs/<NAME>/cloud_spots.json and prints a table

At a row's chemistry and T-P the likelihood is integrated over the power-law cloud's slope and opacity (the run's flat
priors), lnR0 and the offsets. The row's weight under a changed model is that integral over the same integral for the
run's own model. Compared with spots.py the cloud adjusts to the spots, so the reweighting keeps more rows.
"""
import json
import sys

import numpy as np
from retrieval_framework import stellar
from scipy.interpolate import CubicSpline
from scipy.special import logsumexp

import spots as S

AL = np.arange(0.0, 12.01, 0.5)
STEP = 0.12  # dex, opacity
TOP = 6.0  # the run's upper slope


class CloudRun(S.Run):
    """A run whose depths carry two more leading axes, [row, slope, opacity, bin]."""

    def __init__(self, name):
        super().__init__(name)
        run = S.HERE / "runs" / name
        z = np.load(run / "grid.npz")
        cfg = json.loads((run / "config.nas.json").read_text())
        rows = z["row"]
        kb = np.arange(z["kb"][0], z["kb"][-1] + 1e-9, STEP)
        mu = CubicSpline(z["kb"], z["mu"], axis=2)(kb)
        self.mu_grid = CubicSpline(z["al"], mu, axis=1)(AL)
        self.th, self.names = z["theta"], [str(k) for k in z["names"]]
        self.log_l_run = np.load(run / "rows.npz")["log_l"][rows]
        h = self.h[rows][:, None, None, :]
        self.h_grid = np.broadcast_to(h, self.mu_grid.shape)
        at = self.th[:, self.names.index("cloud_alpha")], self.th[:, self.names.index("log10kappa_cloud")]
        lp = np.log10(3.5 / float(z["pivot"]))
        self.kb_run, self.al_run, self.kb, self.pivot_shift = at[1] + at[0] * lp, at[0], kb, lp
        self.mu_row = self.mu[rows]
        lo, hi = cfg["prior_log10kappa_cloud"]
        k35 = kb[None, :] - AL[:, None] * lp
        self.box = (k35 >= lo) & (k35 <= hi)
        self.iw = z["count"] / z["count"].sum()
        self.mu, self.h = self.mu_grid, self.h_grid

    def integral(self, log_l, top):
        """ln of the integral over the cloud with slopes up to ``top``."""
        a = self.box & (AL <= top)[:, None]
        wt = np.where((AL == 0) | (AL == top), 0.5, 1.0)[:, None] * a
        return logsumexp(log_l, axis=(1, 2), b=np.broadcast_to(wt, log_l.shape))

    def at_eps(self, eps):
        """ln L at one eps per bin, [row, slope, opacity]."""
        q = self.g == self.ref
        x0 = np.full(self.mu.shape[:-1], -0.5 * np.log(np.average(eps[q], weights=1.0 / self.sig[q] ** 2)))
        return self.log_l([self.group_terms(g, eps[self.g == g], x0) for g in self.groups])

    def per_visit(self, f, log_pf, t_het, t_phot, grid, log_s):
        """ln L integrated over one spot cover per visit, [row]; and its split over the reference visit's cover."""
        eps = S.eps_of(f, t_het, t_phot, grid, log_s)
        q = self.g == self.ref
        x0 = -0.5 * np.log((eps[:, q] / self.sig[q] ** 2).sum(1) / (1.0 / self.sig[q] ** 2).sum())
        ref_visit = self.visits[self.groups.index(self.ref)]
        others = [v for v in dict.fromkeys(self.visits) if v != ref_visit]
        res = []
        for i, x in enumerate(x0):
            x = np.full(self.mu.shape[:-1], x)
            stack = [[self.group_terms(g, eps[i][self.g == g], x) for g, v in zip(self.groups, self.visits) if v == ref_visit]]
            lp = [log_pf[i]]
            for v in others:
                per = [[self.group_terms(g, eps[j][self.g == g], x) for g, u in zip(self.groups, self.visits) if u == v] for j in range(len(f))]
                stack = [s + p for s in stack for p in per]
                lp = [a + b for a in lp for b in log_pf]
            res.append(logsumexp([self.integral(self.log_l(s), TOP) + p for s, p in zip(stack, lp)], axis=0))
        return logsumexp(res, axis=0), np.stack(res)


def main():
    """Run the slope and the spot cases for every named run."""
    grid = stellar.load_grid(stellar.grid_path())
    for name in sys.argv[1:]:
        run, rng = CloudRun(name), np.random.default_rng(0)
        # the grid's depth at the run's own cloud against the row's saved depth: the interpolation error in sigma
        err = []
        for i in range(0, len(run.th), 7):
            m = CubicSpline(run.kb, CubicSpline(AL, run.mu[i], axis=0)(run.al_run[i]), axis=0)(run.kb_run[i])
            err.append(np.abs(m - run.mu_row[i]).max() / run.sig.min())
        base_l = run.at_eps(np.ones(len(run.d)))
        base = run.integral(base_l, TOP)
        print(f"\n{name}: rows {len(run.th)}, visits {sorted(set(run.visits))}, interpolation error median {np.median(err):.3f} max {np.max(err):.3f} sigma")
        teff, logg, sptype = S.HOSTS[run.key]
        f_mean, f_up, fs, fs_up, ff, ff_up = (0.01 * v for v in S.COVER[sptype])
        log_s = S.bin_log_s(grid, run.obs, logg)
        t_spot, t_fac = 0.418 * teff + 1620.0, teff + 100.0
        at = lambda t: np.array([np.interp(t, grid.teff_k, c) for c in log_s.T])  # noqa: E731
        ratio = lambda t: 1.0 - np.exp(at(t) - at(teff))  # noqa: E731
        res = {f"slope to {top:g}": S.shifts(run, run.integral(base_l, top) - base, rng) for top in (4.0, 8.0, 12.0)}
        p = np.exp(base_l - base[:, None, None]) * run.box * run.iw[:, None, None]
        pa = (p * (AL <= TOP)[:, None]).sum((0, 2))
        res["slope to 12"]["p_slope_run"] = (pa / pa.sum()).tolist()
        cases = [("typical spots", f_mean, t_spot, 0.0), ("spots, +1 sigma", f_up, t_spot, 0.0), ("typical spots + faculae", fs, t_spot, ff),
                 ("spots + faculae, +1 sigma", fs_up, t_spot, ff_up), *[(*c, 0.0) for c in S.PAPER.get(run.key, [])]]
        for lab, f, t, fac in cases:
            fb = np.array([f[g] for g in run.g]) if isinstance(f, dict) else np.full(len(run.d), f)
            res[lab] = S.shifts(run, run.integral(run.at_eps(1.0 / (1.0 - fb * ratio(t) - fac * ratio(t_fac))), TOP) - base, rng)
        few = len(set(run.visits)) < 3
        fn = f_up * np.linspace(0, 4, 9 if few else 6)
        lt, per_f = run.per_visit(fn, S.trapz_log_weights(fn, -0.5 * (fn / f_up) ** 2), t_spot, teff, grid, log_s)
        lab = "informed: half-normal at the +1 sigma cover"
        res[lab] = S.shifts(run, lt - base, rng)
        pf = np.exp(logsumexp(per_f - base + np.log(run.iw), axis=1))
        res[lab] |= {"f": fn.tolist(), "p_f_ref": (pf / pf.sum()).tolist()}
        fn = np.array([0, 0.01, 0.03, 0.06, 0.1, 0.16, 0.25, 0.35, 0.5]) if few else np.array([0, 0.02, 0.06, 0.13, 0.25, 0.5])
        ts = np.linspace(max(0.5 * teff, grid.teff_k[0]), 1.2 * teff, 8)
        per_t = np.stack([run.per_visit(fn, S.trapz_log_weights(fn, np.zeros(len(fn))), t, teff, grid, log_s)[0] for t in ts])
        lab = "free: f 0-50 %, T 0.5-1.2 Teff"
        res[lab] = S.shifts(run, logsumexp(per_t, axis=0) - np.log(len(ts)) - base, rng)
        pt = np.exp(logsumexp(per_t - base + np.log(run.iw), axis=1))
        res[lab] |= {"T": ts.tolist(), "p_T": (pt / pt.sum()).tolist()}
        (S.HERE / "runs" / name / "cloud_spots.json").write_text(json.dumps(res, indent=1))
        for lab, v in res.items():
            print(f"  {lab:46s} ln B {v['lnB']:+6.2f}  ESS {v['ess']:5.0f}/{v['ess0']:.0f}  "
                  + "  ".join(f"{k} {v[k][0]:+.2f}+-{v[k][1]:.2f} (x{v[k][2]:.2f})" for k in S.PAR), flush=True)


if __name__ == "__main__":
    main()
