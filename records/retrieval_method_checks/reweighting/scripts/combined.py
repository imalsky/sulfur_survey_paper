"""Shift of each run's posterior under corrected opacity mixing and corrected spectra, by reweighting its picked rows.

    python combined.py EXACT_DIR NAME [NAME ...] [--data DIR] [--add GROUP=PPM ...] [--soss]

EXACT_DIR/<NAME>.npz holds ``mu`` and ``dmu`` (binned depth, d depth / d lnR0) of the run's rows with exact mixing.
DIR/<planet>/<GROUP>.csv are the corrected spectra in the survey's format, matched to the run's bins by their edges; a bin
the new spectrum lacks is dropped, and a group with no file keeps its old one. --add puts an extra error in quadrature on a group. --soss moves the NIRISS model bins to the
data's true wavelengths, to first order in the label error. Every row keeps its chemistry, T-P and
cloud; lnR0 and the offsets are integrated over as in the run. Writes runs/<NAME>/combined.json.
"""
import argparse
import json
from pathlib import Path

import numpy as np

import spots as S

HELIUM_UM = 1.0833  # um, vacuum: the He I triplet; no fit uses the bin that holds it
EDGE_TOL = 1e-5  # um: two bins are the same when both edges agree to this
# True minus labelled wavelength of the SOSS spectra, nm: exoTEDRF 2.0.0 applied its logged shift with the wrong sign, so the
# error is twice the shift (notes.md "What was wrong in the spectra before the full rerun").
SOSS_NM = {"wasp39b": 1.82, "wasp96b": 0.54, "toi1130b": 0.62, "hatp12b": -0.38, "wasp166b": -0.86, "wasp107b": -1.02}


def new_spectra(run, folder):
    """Return depths and errors with each group of ``folder``/<GROUP>.csv replaced; error infinite where it lacks a bin or holds the helium line."""
    depth, sigma = run.d.copy(), run.sig.copy()
    for g in run.groups:
        f = folder / f"{g}.csv"
        if not f.exists():
            print(f"  {g}: no new spectrum, old one kept")
            continue
        lo, hi, rp, e_lo, e_hi = np.loadtxt(f, delimiter=",", skiprows=1, usecols=(2, 3, 4, 5, 6)).T
        for i in np.flatnonzero(run.g == g):
            k = np.flatnonzero((np.abs(lo - run.obs["wl_lo"][i]) < EDGE_TOL) & (np.abs(hi - run.obs["wl_hi"][i]) < EDGE_TOL))
            depth[i], sigma[i] = (rp[k[0]] ** 2, rp[k[0]] * (e_lo[k[0]] + e_hi[k[0]])) if len(k) else (run.d[i], np.inf)
    sigma[(run.obs["wl_lo"] < HELIUM_UM) & (run.obs["wl_hi"] > HELIUM_UM)] = np.inf
    return depth, sigma


def moved(run, x):
    """Return ``x`` [row, bin] with its NIRISS bins read at the data's true wavelengths."""
    q, x = np.flatnonzero(run.g == "NIRISS"), x.copy()
    q = q[np.argsort(run.obs["wl"][q])]
    x[:, q] += 1e-3 * SOSS_NM[run.key] * np.gradient(x[:, q], run.obs["wl"][q], axis=1)
    return x


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exact", type=Path)
    ap.add_argument("names", nargs="+")
    ap.add_argument("--data", type=Path)
    ap.add_argument("--add", nargs="*", default=[], help="GROUP=PPM")
    ap.add_argument("--soss", action="store_true")
    args = ap.parse_args()
    for name in args.names:
        run = S.Run(name)
        run.iw = run.iw / run.iw.sum()
        one = np.ones(len(run.d))
        old = (run.mu, run.h, run.d, run.sig)
        x = np.load(args.exact / f"{name}.npz")
        n = len(run.mu)
        exact = (x["mu"][:n], (x["dmu"] - 2.0 * x["mu"])[:n])
        d, sig = new_spectra(run, args.data / run.key) if args.data else (run.d, run.sig)
        extra = np.zeros(len(run.d))
        for g, ppm in (a.split("=") for a in args.add):
            extra[run.g == g] = float(ppm) * 1e-6
        new = (d, np.sqrt(sig**2 + extra**2))
        shift = (lambda x: moved(run, x)) if args.soss else (lambda x: x)
        base = run.fixed(one)
        used = np.isfinite(new[1])
        print(f"\n{name}: {len(run.d)} bins, {np.sum(used == 0)} dropped, depth change "
              f"{(d - run.d)[used].min() * 1e6:+.0f} to {(d - run.d)[used].max() * 1e6:+.0f} ppm")
        res = {}
        for lab, (mu, h, dd, ss) in {"mixing": exact + old[2:], "spectra": (*map(shift, old[:2]), *new), "both": (*map(shift, exact), *new)}.items():
            run.mu, run.h, run.d, run.sig = mu, h, dd, ss
            dl = run.fixed(one) - base
            dl = np.where(np.isfinite(dl), dl, -np.inf)
            res[lab] = v = S.shifts(run, dl, np.random.default_rng(0))
            print(f"  {lab:8s} ESS {v['ess']:.0f}/{v['ess0']:.0f}  " + "  ".join(f"{k} {v[k][0]:+.2f}+-{v[k][1]:.2f} (x{v[k][2]:.2f})" for k in S.PAR))
        (S.HERE / "runs" / name / "combined.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
