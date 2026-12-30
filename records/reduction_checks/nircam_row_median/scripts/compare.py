"""Row-by-row test: per-visit report from the least-squares fits (fit/<label>.npz) and the Stage 4 light curves.

Real data, each step arm against the control (real_ctrl):
  - white and per-bin point-to-point scatter of the normalised light curves, and the quoted depth errors;
  - shared noise: mean off-diagonal correlation of the fit residuals between bins, and the share of the residual
    variance in the first principal component;
  - paired change of the spectrum (arm - ctrl): mean, slope (weights 1/sigma, sigma = the control's errors) and the
    high-pass rms about that line; errors from a moving-block bootstrap (blocks of 20 integrations, the same
    blocks in every bin) of the linear paired regression of the normalised light-curve difference on [unit-depth
    transit template, 1, t, exp(-dt/tau), y], tau = 1/r1 of the white fit;
  - the white light: paired depth change with the same bootstrap (the transit-shaped part of the subtracted level);
  - ours minus each published spectrum (rebinned to our bins by averaging the published bins whose centres fall in
    ours): mean and slope, control and arm.
Injection (when inj_<arm> fits exist): recovered = inj_<arm> - real_<arm> per bin; truth from the injection model;
slope, mean, band amplitude of recovered - truth for each arm, and of (arm - ctrl).
usage: compare.py TARGET ARM [ARM ...]   writes <R>/<target>/report_<arm>.json and prints it
"""
import glob
import json
import os
import sys

import batman
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fitlabel import adapter  # noqa: E402
from rowcfg import P, R, VISITS, inj_depth_ppm  # noqa: E402

PUB = f"{P}/records/published_spectra/pass_bar_references"


def ptp(x):
    x = x[np.isfinite(x)]
    return float(np.std(np.diff(x)) / np.sqrt(2))


def load(target, label):
    p = f"{R}/{target}/fit/{label}.npz"
    return dict(np.load(p)) if os.path.exists(p) else None


def line(w, d, sig):
    x = w - w.mean()
    co = np.polyfit(x, d, 1, w=1 / sig)
    return co[0], d.mean(), float(np.std(d - np.polyval(co, x)))


def template(t, u, orb, per, depth):
    p = batman.TransitParams()
    p.t0, p.per, p.a, p.inc, p.ecc, p.w = orb["t0"], per, orb["a"], orb["inc"], 0.0, 90.0
    p.limb_dark, p.u, p.rp = "quadratic", list(u), np.sqrt(depth)
    m = batman.TransitModel(p, t)
    f1 = m.light_curve(p)
    p.rp = np.sqrt(depth + 1e-4)
    return (m.light_curve(p) - f1) / 1e-4 * 1e-6


def paired(target, A, B, nboot=500, block=20):
    """Paired linear depth change A - B per bin and white, with block-bootstrap errors."""
    _, _, fl = adapter(target)
    t = A["t"]
    n = len(t)
    dt = t - t[0]
    tau = 1.0 / 40.0
    y = A["ypos"]
    ys = (y - np.nanmean(y)) / np.nanstd(y)
    lc_u = [None] * A["norm"].shape[0]
    path = glob.glob(f"{R}/{target}/s4/real_ctrl/S4_*/*/*LCData.h5")[0]
    lc = adapter(target)[0](path)
    lds = lc["ld_quad"]
    series = [(A["norm"][i], B["norm"][i], lds[i]) for i in range(len(lc_u))]
    series.append((A["white_norm"], B["white_norm"], np.nanmean(lds, axis=0)))
    good = np.ones(n, bool)
    for a, b, _ in series:
        good &= np.isfinite(a) & np.isfinite(b)
    X, D, beta, Rr = [], [], [], []
    for a, b, u in series:
        d = (a / np.median(a[good]) - b / np.median(b[good]))[good]
        x = np.column_stack([template(t[good], u, fl.ORBIT, fl.PER, (A["white_depth"]) * 1e-6), np.ones(good.sum()),
                             dt[good] - dt[good].mean(), np.exp(-dt[good] / tau), ys[good]])
        bb = np.linalg.lstsq(x, d, rcond=None)[0]
        X.append(x)
        D.append(d)
        beta.append(bb)
        Rr.append(d - x @ bb)
    d0 = np.array([b[0] for b in beta])
    rng = np.random.default_rng(1)
    m = good.sum()
    nb = int(np.ceil(m / block))
    pinv = [np.linalg.pinv(x)[0] for x in X]
    boots = np.empty((nboot, len(series)))
    for k in range(nboot):
        st = rng.integers(0, m - block + 1, nb)
        ii = (st[:, None] + np.arange(block)[None, :]).ravel()[:m]
        boots[k] = [pinv[i] @ (X[i] @ beta[i] + Rr[i][ii]) for i in range(len(series))]
    return d0, boots


def pub_cmp(target, wl, wh, d, sig):
    planet = target.split("_")[0]
    filt = VISITS[target]["filt"]
    out = {}
    for f in sorted(glob.glob(f"{PUB}/{planet}/{filt}_*.csv")):
        z = pd.read_csv(f)
        dz = z["rp/rs"].values ** 2 * 1e6
        wz = z["wave"].values
        reb = np.array([np.mean(dz[(wz >= a) & (wz < b)]) if np.any((wz >= a) & (wz < b)) else np.nan
                        for a, b in zip(wl, wh)])
        ok = np.isfinite(reb)
        sl, mn, _ = line(0.5 * (wl + wh)[ok], d[ok] - reb[ok], sig[ok])
        out[os.path.basename(f)[:-4]] = {"slope": sl, "mean": mn, "nbins": int(ok.sum())}
    return out


def band_amp(w, d, sig, band):
    inb = (w >= band[0]) & (w < band[1])
    co = np.polyfit(w[~inb] - w.mean(), d[~inb], 1, w=1 / sig[~inb])
    return float(np.mean(d[inb] - np.polyval(co, w[inb] - w.mean())))


def main():
    target, arms = sys.argv[1], sys.argv[2:]
    C = load(target, "real_ctrl")
    wl, wh = C["wave_low"], C["wave_hi"]
    w = 0.5 * (wl + wh)
    sig = C["depth_err"]
    report = {"target": target}
    for arm in arms:
        A = load(target, f"real_{arm}")
        if A is None:
            continue
        r = {}
        r["white_ptp_ctrl"], r["white_ptp_arm"] = ptp(C["white_norm"]), ptp(A["white_norm"])
        bc = np.array([ptp(x) for x in C["norm"]])
        ba = np.array([ptp(x) for x in A["norm"]])
        r["bin_ptp_ratio_median"], r["bin_ptp_ratio_min"], r["bin_ptp_ratio_max"] = \
            float(np.median(ba / bc)), float(np.min(ba / bc)), float(np.max(ba / bc))
        r["quoted_err_ratio_median"] = float(np.median(A["depth_err"] / C["depth_err"]))
        r["white_err_ctrl"], r["white_err_arm"] = float(C["white_err"]), float(A["white_err"])
        for nm, Z in (("ctrl", C), ("arm", A)):
            res = Z["resid"]
            ok = np.all(np.isfinite(res), axis=0)
            cc = np.corrcoef(res[:, ok])
            r[f"resid_corr_{nm}"] = float(cc[np.triu_indices(len(cc), 1)].mean())
            ev = np.linalg.eigvalsh(np.cov(res[:, ok]))
            r[f"pc1_share_{nm}"] = float(ev[-1] / ev.sum())
        dd = A["depth"] - C["depth"]
        sl, mn, hp = line(w, dd, sig)
        d0, boots = paired(target, A, C)
        bsl = np.array([line(w, b[:-1], sig)[0] for b in boots])
        bmn = boots[:, :-1].mean(axis=1)
        bhp = np.array([line(w, b[:-1], sig)[2] for b in boots])
        r.update({"lsq_change_slope": sl, "lsq_change_mean": mn, "lsq_change_highpass_rms": hp,
                  "paired_slope": line(w, d0[:-1], sig)[0], "paired_slope_err": float(bsl.std()),
                  "paired_mean": float(d0[:-1].mean()), "paired_mean_err": float(bmn.std()),
                  "paired_highpass_rms": line(w, d0[:-1], sig)[2], "paired_highpass_boot_median": float(np.median(bhp)),
                  "white_transit_part_ppm": float(d0[-1]), "white_transit_part_err": float(boots[:, -1].std()),
                  "pub_ctrl": pub_cmp(target, wl, wh, C["depth"], sig), "pub_arm": pub_cmp(target, wl, wh, A["depth"], sig),
                  "depth_change_per_bin": dd.tolist()})
        # injection
        inj = {}
        for kind in ("inj", "stress"):
            IC, IA, RA = load(target, f"{kind}_ctrl"), load(target, f"{kind}_{arm}"), A
            if IC is None or IA is None:
                continue
            mfile = f"{R}/{target}/inj_{kind}_model.npz"
            M = np.load(mfile)
            import h5py
            f = glob.glob(f"{P}/data/inhouse_reductions/{target}/nrcalong/Stage3/S3_*/ap*_bg*/*SpecData.h5")[0]
            with h5py.File(f, "r") as h:
                xs, ws, med = h["x"][:], h["wave_1d"][:], np.nanmedian(h["optspec"][:], axis=0)
            truth = np.array([np.sum(med[(ws >= a) & (ws < b)] * M["dep_ppm"][xs][(ws >= a) & (ws < b)]) /
                              np.sum(med[(ws >= a) & (ws < b)]) for a, b in zip(wl, wh)])
            rc = IC["depth"] - C["depth"]
            ra = IA["depth"] - RA["depth"]
            band = VISITS[target]["band"]
            e = {}
            for nm, rec in (("ctrl", rc), ("arm", ra)):
                sl_, mn_, hp_ = line(w, rec - truth, sig)
                e[nm] = {"slope_vs_truth": sl_, "mean_vs_truth": mn_, "band_vs_truth": band_amp(w, rec, sig, band) -
                         band_amp(w, truth, sig, band), "recovered": rec.tolist()}
            sl_, mn_, _ = line(w, ra - rc, sig)
            e["arm_minus_ctrl"] = {"slope": sl_, "mean": mn_, "band": band_amp(w, ra - rc, sig, band)}
            e["truth"] = truth.tolist()
            e["truth_slope"], e["truth_band"] = line(w, truth, sig)[0], band_amp(w, truth, sig, band)
            inj[kind] = e
        r["injection"] = inj
        report[arm] = r
    json.dump(report, open(f"{R}/{target}/report.json", "w"), indent=1, default=float)
    short = {a: {k: v for k, v in report[a].items() if k not in ("depth_change_per_bin",)} for a in arms if a in report}
    print(json.dumps(short, indent=1, default=lambda x: round(float(x), 3)))


if __name__ == "__main__":
    main()
