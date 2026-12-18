"""Stage 3 comparison of the jump paths on the stand-in: flux levels, their time dependence, and transit depths.

usage: s3_compare.py WORK_DIR PROD_SPECTRUM_CSV LD_CSV

For each run runs/<input>_<method>/s3 (Eureka! optimal spectra, WASP-166b's saved Stage 3 control file):
- level: median over integrations of method/tp - 1, white light and each R=100 bin of the production spectrum;
- time dependence: per-integration white and bin ratio method/tp, its rms, and the difference in-minus-out of the
  injected transit window;
- depth: a linear least-squares fit F = c0 + c1 tau + c2 s(t), with s(t) the injected 3000 ppm transit shape
  (fake orbit, the bin's quadratic limb darkening), gives the recovered injected depth; inj3000 minus orig per
  method is the recovered injection (truth 3000 ppm); method minus tp, paired, in ppm and in units of the
  production bin error (2 Rp/Rs sigma).
"""

import glob
import json
import sys

import batman
import h5py
import numpy as np

work, prod_csv, ld_csv = sys.argv[1], sys.argv[2], sys.argv[3]
DELTA = 3000e-6
orbit = json.load(open(f"{work}/tables/orbit_fake60.json"))["detectors"]["nrs1"]
PERIOD = 0.0859

prod = np.loadtxt(prod_csv, delimiter=",", skiprows=1)  # index, wave, wave_low, wave_hig, rp/rs, err_low, err_hih
lo, hi = prod[:, 2], prod[:, 3]
rp = prod[:, 4]
err_depth = 2 * rp * 0.5 * (prod[:, 5] + prod[:, 6])
ld = np.genfromtxt(ld_csv, delimiter=",", names=True)


def ld_for(w):
    """Quadratic limb-darkening coefficients at wavelength w."""
    k = np.searchsorted(ld["wave_lo_um"], w, side="right") - 1
    k = np.clip(k, 0, len(ld) - 1)
    return ld["u1"][k], ld["u2"][k]


def shape(t, u1, u2):
    """In-transit decrement of the injected transit at times t."""
    p = batman.TransitParams()
    p.t0, p.per, p.a, p.inc, p.ecc, p.w = orbit["t0_bmjd"], PERIOD, orbit["a_rs"], orbit["inc"], 0.0, 90.0
    p.limb_dark, p.u, p.rp = "quadratic", [u1, u2], orbit["rp"]
    m = batman.TransitModel(p, t)
    f0 = m.light_curve(p)
    p.rp = np.sqrt(orbit["rp"] ** 2 + DELTA)
    return 1 - m.light_curve(p) / f0  # in-transit decrement of the injection, ~DELTA at centre


def load(name):
    """Stage 3 optimal spectrum of one run, or None when it has none."""
    f = glob.glob(f"{work}/runs/{name}/s3/S3_*/ap*/S3_*_SpecData.h5")
    if not f:
        return None
    with h5py.File(f[0], "r") as h:
        return {
            "flux": np.asarray(h["optspec"][:], float),
            "err": np.asarray(h["opterr"][:], float),
            "wave": np.asarray(h["wave_1d"][:], float),
            "time": np.asarray(h["time"][:], float),
        }


def lightcurves(d):
    """White light curve, per-bin light curves and per-bin NaN counts of one run."""
    w = d["wave"]
    fl = d["flux"]
    cols = [(w >= a) & (w < b) for a, b in zip(lo, hi)]
    white = (w >= lo[0]) & (w < hi[-1])
    lcs = [np.nansum(fl[:, c], axis=1) for c in cols]
    return np.nansum(fl[:, white], axis=1), np.array(lcs), [np.isnan(fl[:, c]).sum() for c in cols]


def fit_depth(t, y, s):
    """Recovered injected depth and its error, in ppm, from a linear least-squares fit."""
    tau = t - t.mean()
    X = np.column_stack([np.ones_like(t), tau, s / DELTA])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    cov = np.linalg.inv(X.T @ X) * resid.var(ddof=3)
    k = -beta[2] / beta[0]
    return k * 1e6, np.sqrt(cov[2, 2]) / beta[0] * 1e6


runs = {n: load(n) for n in ("orig_sc", "orig_tp", "orig_nj", "orig_tp10", "inj3000_sc", "inj3000_tp", "inj3000_nj")}
runs = {k: v for k, v in runs.items() if v is not None}
print("runs with Stage 3:", list(runs))
LC = {k: lightcurves(v) for k, v in runs.items()}
t = next(iter(runs.values()))["time"]
bw = 0.5 * (lo + hi)
s_white = shape(t, *ld_for(np.array([np.median(bw)])))
S_bins = np.array([shape(t, *ld_for(np.array([x]))) for x in bw])
in_tr = s_white > 0.5 * s_white.max()
print(f"integrations in the injected window: {in_tr.sum()} of {t.size}")
print(
    f"production bin depth errors: median {np.median(err_depth) * 1e6:.0f} ppm,"
    f" range {err_depth.min() * 1e6:.0f}-{err_depth.max() * 1e6:.0f}"
)

for inp in ("orig", "inj3000"):
    ref = f"{inp}_tp"
    if ref not in LC:
        continue
    wr, br, nr = LC[ref]
    for m in ("sc", "nj", "tp10"):
        k = f"{inp}_{m}"
        if k not in LC:
            continue
        w, b, n = LC[k]
        rw = w / wr - 1
        rb = b / br - 1
        print(f"\n{k} against {ref}:")
        print(f"  NaN optimal-spectrum points per bin (method, tp): {sum(n)}, {sum(nr)}")
        print(
            f"  white level {np.median(rw) * 1e6:+.1f} ppm, per-int rms {np.std(rw) * 1e6:.1f} ppm, "
            f"in-minus-out of window {(rw[in_tr].mean() - rw[np.logical_not(in_tr)].mean()) * 1e6:+.1f} ppm, "
            f"slope over the file {np.polyfit(t - t.mean(), rw, 1)[0] * 1e6 * (t[-1] - t[0]):+.1f} ppm"
        )
        lev = np.median(rb, axis=1) * 1e6
        rms = np.std(rb, axis=1) * 1e6
        inout = (rb[:, in_tr].mean(axis=1) - rb[:, np.logical_not(in_tr)].mean(axis=1)) * 1e6
        print(
            f"  bins: level median {np.median(lev):+.1f} ppm, range {lev.min():+.1f} to {lev.max():+.1f};"
            f" per-int rms median "
            f"{np.median(rms):.1f}, largest {rms.max():.1f} ppm; in-minus-out rms {np.sqrt(np.mean(inout ** 2)):.1f}, "
            f"largest |{np.abs(inout).max():.1f}| ppm"
        )
        worst = np.argsort(np.abs(lev))[::-1][:3]
        print("  largest level bins:", ", ".join(f"{bw[j]:.3f} um {lev[j]:+.1f} ppm" for j in worst))

print("\nrecovered injected depth (fit of the 3000 ppm shape; truth 3000 for inj3000 minus orig):")
D = {}
for k in LC:
    w, b, _ = LC[k]
    dw = fit_depth(t, w, s_white)
    db = np.array([fit_depth(t, b[j], S_bins[j]) for j in range(len(bw))])
    D[k] = (dw, db)
    print(
        f"  {k}: white {dw[0]:+.1f} +- {dw[1]:.1f} ppm; bins median {np.median(db[:, 0]):+.1f},"
        f" median error {np.median(db[:, 1]):.0f} ppm"
    )
for m in ("sc", "tp", "nj"):
    if f"inj3000_{m}" in D and f"orig_{m}" in D:
        (wi, bi), (wo, bo) = D[f"inj3000_{m}"], D[f"orig_{m}"]
        rec = bi[:, 0] - bo[:, 0]
        print(
            f"  {m}: inj3000 - orig white {wi[0] - wo[0]:+.2f} ppm (truth 3000); bins mean {rec.mean():+.2f},"
            f" rms about 3000 "
            f"{np.sqrt(np.mean((rec - 3000) ** 2)):.2f} ppm, range {rec.min():+.1f} to {rec.max():+.1f}"
        )
print("\npaired depth differences, method minus tp, same input (ppm; units of the production bin error):")
for inp in ("orig", "inj3000"):
    for m in ("sc", "nj", "tp10"):
        a, r = D.get(f"{inp}_{m}"), D.get(f"{inp}_tp")
        if a is None or r is None:
            continue
        dw = a[0][0] - r[0][0]
        db = a[1][:, 0] - r[1][:, 0]
        z = db / (err_depth * 1e6)
        print(
            f"  {inp} {m}-tp: white {dw:+.2f} ppm; bins rms {np.sqrt(np.mean(db ** 2)):.2f} ppm,"
            f" largest {db[np.argmax(np.abs(db))]:+.2f} ppm"
            f" at {bw[np.argmax(np.abs(db))]:.3f} um; in bin errors rms {np.sqrt(np.mean(z ** 2)):.3f},"
            f" largest {np.abs(z).max():.3f}"
        )
for m in ("sc", "nj"):
    keys = [f"inj3000_{m}", f"orig_{m}", "inj3000_tp", "orig_tp"]
    if all(k in D for k in keys):
        rec_m = D[keys[0]][1][:, 0] - D[keys[1]][1][:, 0]
        rec_t = D[keys[2]][1][:, 0] - D[keys[3]][1][:, 0]
        dd = rec_m - rec_t
        dwh = (D[keys[0]][0][0] - D[keys[1]][0][0]) - (D[keys[2]][0][0] - D[keys[3]][0][0])
        print(
            f"  recovered injection, {m} minus tp: white {dwh:+.2f} ppm;"
            f" bins rms {np.sqrt(np.mean(dd ** 2)):.2f}, largest "
            f"{dd[np.argmax(np.abs(dd))]:+.2f} ppm;"
            f" in bin errors rms {np.sqrt(np.mean((dd / (err_depth * 1e6)) ** 2)):.3f}"
        )
