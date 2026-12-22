"""Spots and a wider cloud-slope prior with the cloud free to respond: posterior shifts from nas/cloud_grid.py's depths.

    python cloud_spots.py NAME [NAME ...]      writes runs/<NAME>/cloud_spots.json and prints a table

NAME:all uses the grids of every row (nas/cloud_grid.py I/K: slopes up to 6), one process per file, and writes
cloud_spots_all.json.

At a row's chemistry and T-P the likelihood is integrated over the power-law cloud's slope and opacity (the run's flat
priors), lnR0 and the offsets. The row's weight under a changed model is that integral over the same integral for the
run's own model. Compared with spots.py the cloud adjusts to the spots, so the reweighting keeps more rows. ln B of a
slope limit is for a flat prior up to that limit.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from retrieval_framework import stellar
from scipy.interpolate import CubicSpline
from scipy.special import logsumexp

import spots as S

AL_STEP = 0.5
STEP = 0.12  # dex, opacity
TOP = 6.0  # the run's upper slope
# spot cover of the informed prior in units of the +1 sigma cover: fine near zero, where precise spectra put it
F_NODES = {2: (0, 0.06, 0.12, 0.2, 0.3, 0.42, 0.56, 0.75, 1.0, 1.4, 2.0, 3.0), 3: (0, 0.08, 0.16, 0.26, 0.38, 0.55, 0.8, 1.2, 2.0, 3.0)}
INFORMED, FREE = "informed: half-normal at the +1 sigma cover", "free: f 0-50 %, T 0.5-1.2 Teff"


class CloudRun(S.Run):
    """A run whose depths carry two more leading axes, [row, slope, opacity, bin]."""

    def __init__(self, name, file=None):
        super().__init__(name)
        run = S.HERE / "runs" / name
        z = np.load(file or run / "grid.npz")
        cfg = json.loads((run / "config.nas.json").read_text())
        rows = z["row"]
        kb = np.arange(z["kb"][0], z["kb"][-1] + 1e-9, STEP)
        self.al = np.arange(0.0, z["al"][-1] + 1e-9, AL_STEP)
        self.mu_row, h = self.mu[rows], self.h[rows][:, None, None, :]
        self.mu = CubicSpline(z["al"], CubicSpline(z["kb"], z["mu"], axis=2)(kb), axis=1)(self.al)
        self.h = np.broadcast_to(h, self.mu.shape)
        self.th, self.names = z["theta"], [str(k) for k in z["names"]]
        lp = np.log10(3.5 / float(z["pivot"]))  # the run's opacity is at 3.5 um, the grid's at the pivot
        self.al_run = self.th[:, self.names.index("cloud_alpha")]
        self.kb_run, self.kb = self.th[:, self.names.index("log10kappa_cloud")] + self.al_run * lp, kb
        lo, hi = cfg["prior_log10kappa_cloud"]
        k35 = kb[None, :] - self.al[:, None] * lp
        self.box = ((k35 >= lo) & (k35 <= hi)).astype(float)
        # below the grid the cloud is invisible (checked against the rows' own depths), so that prior range is one node
        self.box[:, 0] += np.maximum(kb[0] - (lo + self.al * lp), 0.0) / STEP
        self.iw = z["count"].astype(float)

    def integral(self, log_l, top):
        """ln of the integral over the cloud with slopes up to ``top``."""
        wt = np.where((self.al == 0) | (self.al == top), 0.5, 1.0)[:, None] * self.box * (self.al <= top)[:, None]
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


def per_row(job):
    """ln of each row's weight under every case, and what else the table needs, for one grid file."""
    name, file = job
    grid, run = stellar.load_grid(stellar.grid_path()), CloudRun(name, file)
    # the grid's depth at the run's own cloud against the row's saved depth: the interpolation error in sigma
    err = []
    for i in range(0, len(run.th), 7):
        m = CubicSpline(run.al, run.mu[i], axis=0)(run.al_run[i])
        m = CubicSpline(run.kb, m, axis=0)(np.clip(run.kb_run[i], run.kb[0], run.kb[-1]))
        err.append((np.abs(m - run.mu_row[i]) / run.sig).max())
    base_l = run.at_eps(np.ones(len(run.d)))
    base = run.integral(base_l, TOP)
    teff, logg, sptype = S.HOSTS[run.key]
    f_mean, f_up, fs, fs_up, ff, ff_up = (0.01 * v for v in S.COVER[sptype])
    log_s = S.bin_log_s(grid, run.obs, logg)
    t_spot, t_fac = 0.418 * teff + 1620.0, teff + 100.0
    at = lambda t: np.array([np.interp(t, grid.teff_k, c) for c in log_s.T])  # noqa: E731
    ratio = lambda t: 1.0 - np.exp(at(t) - at(teff))  # noqa: E731
    d = {f"slope to {t:g}": run.integral(base_l, t) - np.log(t / TOP) - base for t in (4.0, 8.0, 12.0) if t <= run.al[-1]}
    cases = [("typical spots", f_mean, t_spot, 0.0), ("spots, +1 sigma", f_up, t_spot, 0.0), ("typical spots + faculae", fs, t_spot, ff),
             ("spots + faculae, +1 sigma", fs_up, t_spot, ff_up), *[(*c, 0.0) for c in S.PAPER.get(run.key, [])]]
    for lab, f, t, fac in cases:
        fb = np.array([f[g] for g in run.g]) if isinstance(f, dict) else np.full(len(run.d), f)
        d[lab] = run.integral(run.at_eps(1.0 / (1.0 - fb * ratio(t) - fac * ratio(t_fac))), TOP) - base
    few = len(set(run.visits)) < 3
    fn = f_up * np.array(F_NODES[2 if few else 3])
    total, per_f = run.per_visit(fn, S.trapz_log_weights(fn, -0.5 * (fn / f_up) ** 2), t_spot, teff, grid, log_s)
    d[INFORMED] = total - base
    nodes = {"f": (fn, per_f - base)}
    fn = np.array([0, 0.01, 0.03, 0.06, 0.1, 0.16, 0.25, 0.35, 0.5]) if few else np.array([0, 0.02, 0.06, 0.13, 0.25, 0.5])
    ts = np.linspace(max(0.5 * teff, grid.teff_k[0]), 1.2 * teff, 8)
    per_t = np.stack([run.per_visit(fn, S.trapz_log_weights(fn, np.zeros(len(fn))), t, teff, grid, log_s)[0] for t in ts])
    d[FREE] = logsumexp(per_t, axis=0) - np.log(len(ts)) - base
    nodes["T"] = ts, per_t - base
    return {"dlnl": d, "nodes": nodes, "th": run.th, "iw": run.iw, "err": err, "names": run.names, "visits": sorted(set(run.visits))}


class Rows:
    """The rows of every file together, as spots.shifts reads them."""

    def __init__(self, parts):
        self.th, iw = (np.concatenate([p[k] for p in parts]) for k in ("th", "iw"))
        self.iw, self.names = iw / iw.sum(), parts[0]["names"]


def main():
    """Run the slope and the spot cases for every named run."""
    for arg in sys.argv[1:]:
        name, wide = arg.split(":")[0], arg.endswith(":all")
        files = sorted((S.HERE / "runs" / "_grid").glob(f"{name}_all_c*.npz")) if wide else [S.HERE / "runs" / name / "grid.npz"]
        with ProcessPoolExecutor(len(files)) as pool:
            parts = list(pool.map(per_row, [(name, f) for f in files]))
        run, rng, err = Rows(parts), np.random.default_rng(0), np.concatenate([p["err"] for p in parts])
        print(f"\n{name}: files {len(files)}, rows {len(run.iw)}, visits {parts[0]['visits']}, "
              f"interpolation error median {np.median(err):.3f} max {np.max(err):.3f} sigma")
        res = {k: S.shifts(run, np.concatenate([p["dlnl"][k] for p in parts]), rng) for k in parts[0]["dlnl"]}
        for lab, k in ((INFORMED, "f"), (FREE, "T")):
            p = np.exp(logsumexp(np.concatenate([q["nodes"][k][1] for q in parts], axis=1) + np.log(run.iw), axis=1))
            res[lab] |= {k: parts[0]["nodes"][k][0].tolist(), f"p_{k}": (p / p.sum()).tolist()}
        (S.HERE / "runs" / name / ("cloud_spots_all.json" if wide else "cloud_spots.json")).write_text(json.dumps(res, indent=1))
        for lab, v in res.items():
            print(f"  {lab:46s} ln B {v['lnB']:+6.2f}  ESS {v['ess']:5.0f}/{v['ess0']:.0f}  "
                  + "  ".join(f"{k} {v[k][0]:+.2f}+-{v[k][1]:.2f} (x{v[k][2]:.2f})" for k in S.PAR), flush=True)


if __name__ == "__main__":
    main()
