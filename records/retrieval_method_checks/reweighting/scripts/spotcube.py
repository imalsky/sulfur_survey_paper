"""Log-likelihood of a run's rows on a grid of spot covers per visit and one spot temperature, with corrected data.

    python spotcube.py NAME[+NAME] [--data DIR] [--add GROUP=PPM ...] [--soss] [--common]

Rows come from runs/<NAME>, their exactly mixed spectra from exact/out. lnR0 and the group offsets are integrated over (spots.Run). Writes runs/<NAME>/cube.npz: ``logl``
[T, f_1, ..., f_nvisit, row] with the visits in ``visits`` order (reference visit first), ``base`` [row] at no spots with the
corrected spectra, ``old`` [row] under the run's own likelihood. A prior on the covers and the temperature is applied later.
"""
import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
from retrieval_framework import stellar

import combined as K
import hfit
import spots as S

F = np.array([0, 0.004, 0.008, 0.012, 0.016, 0.021, 0.027, 0.034, 0.043, 0.055, 0.07, 0.09, 0.12, 0.17, 0.25, 0.4])
F3 = F[[0, 2, 4, 6, 8, 10, 12, 14, 15]]  # three visits or more
DT = np.array([-1900, -1600, -1300, -1050, -800, -600, -400, -200, -100, 100, 200, 400.0])  # K, spot minus photosphere


def load(name, args):
    """Return the rows of a run with exactly mixed spectra and corrected data, and what turns their new ln L into a weight.

    ``old`` is ln of the row's own likelihood less that of its lnR0's conditional density (hfit.py), so the new integrated
    likelihood over exp(old) is the weight ratio. Several samples of one run (NAME+NAME) are joined.
    """
    parts = name.split("+")
    rows = [np.load(S.HERE / "runs" / p / "rows.npz") for p in parts]
    x = [np.load(S.HERE / "exact/out" / f"{p}.npz") for p in parts]
    o = dict(np.load(S.HERE / "runs" / parts[0] / "observations.npz"))
    cfg = json.loads((S.HERE / "runs" / parts[0] / "config.nas.json").read_text())
    run = S.Run.__new__(S.Run)
    run.name, run.key = parts[-1], name.split("_")[0]
    run.mu, dmu = (np.concatenate([p[k] for p in x]) for k in ("mu", "dmu"))
    run.h = dmu - 2 * run.mu
    src = x if "theta" in x[0].files else rows  # an unfinished run's rows have no theta of their own
    run.th, run.names = np.concatenate([r["theta"] for r in src]), [str(k) for k in src[0]["names"]]
    # one sample: its importance weights; several: together they hold every point that matters, so the posterior weights
    iw = rows[0]["iw"] if len(parts) == 1 else np.exp(np.concatenate([r["log_w"] for r in rows]))
    run.iw = iw / iw.sum()
    run.obs, run.d, run.sig, run.g = o, o["depth"], o["sigma"], o["group"].astype(str)
    run.groups, run.ref = list(dict.fromkeys(run.g)), cfg["offset_reference"]
    run.visits = [S.VISITS.get(g, g) for g in run.groups]
    own = S.HERE / "runs" / parts[0] / "observations_run.npz"  # the spectra the rows were drawn under, on the same bins
    final = run.d, run.sig
    if own.exists():
        z = np.load(own)
        run.d, run.sig = z["depth"], z["sigma"]
    old = np.concatenate([r["log_l"] for r in rows]) - hfit.log_h(run, False)[0]
    run.d, run.sig = final
    d, sig = K.new_spectra(run, args.data / run.key) if args.data else (run.d, run.sig)
    extra = np.zeros(len(run.d))
    for g, ppm in (a.split("=") for a in args.add):
        extra[run.g == g] = float(ppm) * 1e-6
    run.d, run.sig = d, np.sqrt(sig**2 + extra**2)
    if args.soss:
        run.mu, run.h = K.moved(run, run.mu), K.moved(run, run.h)
    return run, old


def cube(run, f, temps, teff, grid, log_s):
    """Return ln L [T, f per visit ..., row]."""
    q = run.g == run.ref
    ref_visit = run.visits[run.groups.index(run.ref)]
    others = [v for v in dict.fromkeys(run.visits) if v != ref_visit]
    out = np.empty((len(temps), *(len(f),) * (1 + len(others)), len(run.mu)), np.float32)
    in_visit = lambda v: [g for g, u in zip(run.groups, run.visits) if u == v]  # noqa: E731
    for a, t in enumerate(temps):
        eps = S.eps_of(f, t, teff, grid, log_s)
        x0 = -0.5 * np.log((eps[:, q] / run.sig[q] ** 2).sum(1) / (1.0 / run.sig[q] ** 2).sum())
        for i, x in enumerate(np.multiply.outer(x0, np.ones(len(run.mu)))):
            terms = {(v, j): [run.group_terms(g, eps[j][run.g == g], x) for g in in_visit(v)] for v in others for j in range(len(f))}
            base = [run.group_terms(g, eps[i][run.g == g], x) for g in in_visit(ref_visit)]
            for js in product(range(len(f)), repeat=len(others)):
                out[(a, i, *js)] = run.log_l(base + [p for v, j in zip(others, js) for p in terms[v, j]])
    return out, [ref_visit, *others]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--data", type=Path)
    ap.add_argument("--add", nargs="*", default=[], help="GROUP=PPM")
    ap.add_argument("--soss", action="store_true")
    ap.add_argument("--common", action="store_true", help="one cover for every visit")
    args = ap.parse_args()
    run, old = load(args.name, args)
    if args.common:
        run.visits = ["all visits"] * len(run.groups)
    teff, logg, _ = S.HOSTS[run.key]
    grid = stellar.load_grid(stellar.grid_path())
    log_s = S.bin_log_s(grid, run.obs, logg)
    f = F if len(set(run.visits)) < 3 else F3
    temps = teff + DT[(teff + DT) > grid.teff_k[0]]
    logl, visits = cube(run, f, temps, teff, grid, log_s)
    np.savez(S.HERE / "runs" / run.name / "cube.npz", logl=logl, f=f, temps=temps, visits=visits, base=run.fixed(np.ones(len(run.d))), old=old,
             teff=teff, th=run.th, names=run.names, iw=run.iw)
    print(args.name, "visits", visits, logl.shape, "T", temps, "grid T from", grid.teff_k[0])


if __name__ == "__main__":
    main()
