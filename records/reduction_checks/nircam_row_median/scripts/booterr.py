"""Row test, benefit measure: true slope and band errors of one fitted spectrum (fit/<label>.npz) from a joint
moving-block bootstrap of its light-curve residuals (the same time blocks in every bin and the white light).
Per bin the depth is treated as the linear estimator of the fit: the first row of the pseudo-inverse of
[unit-depth transit template, 1, t, exp(-dt/tau), y] over the good integrations; a bootstrap draw puts the resampled
residual blocks through it. From each draw of the depth vector: slope (weights 1/sigma, sigma = the label's quoted
errors), and band amplitudes after removing the offset (mean of the band bins minus the mean of the other bins).
Errors = standard deviation over the draws. Block lengths 5, 15 (headline) and 30 min.
usage: booterr.py TARGET LABEL [LABEL ...]   writes <R>/<target>/booterr.json (merged) and prints"""
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fitlabel import adapter  # noqa: E402
from rowcfg import R, VISITS  # noqa: E402
from compare import template  # noqa: E402

BANDS = {"F444W": {"CO2": (4.20, 4.40), "SO2": (3.95, 4.10)}, "F322W2": {"CH4": (3.20, 3.40), "H2O": (2.60, 2.90)}}
NBOOT = 1000


def main():
    target, labels = sys.argv[1], sys.argv[2:]
    _, _, fl = adapter(target)
    lc = adapter(target)[0](glob.glob(f"{R}/{target}/s4/real_ctrl/S4_*/*/*LCData.h5")[0])
    lds = lc["ld_quad"]
    bands = BANDS[VISITS[target]["filt"]]
    path = f"{R}/{target}/booterr.json"
    out = json.load(open(path)) if os.path.exists(path) else {}
    for label in labels:
        A = dict(np.load(f"{R}/{target}/fit/{label}.npz"))
        t = A["t"]
        dt = t - t[0]
        cad = float(np.median(np.diff(t))) * 1440.0
        y = A["ypos"]
        ys = (y - np.nanmean(y)) / np.nanstd(y)
        res = np.vstack([A["resid"], A["white_resid"][None]])
        good = np.all(np.isfinite(res), axis=0) & np.isfinite(ys)
        m = int(good.sum())
        w = 0.5 * (A["wave_low"] + A["wave_hi"])
        sig = A["depth_err"]
        rows = []
        for i in range(res.shape[0]):
            u = lds[i] if i < len(lds) else np.nanmean(lds, axis=0)
            x = np.column_stack([template(t[good], u, fl.ORBIT, fl.PER, A["white_depth"] * 1e-6), np.ones(m),
                                 dt[good] - dt[good].mean(), np.exp(-dt[good] / (1 / 40.0)), ys[good]])
            rows.append(np.linalg.pinv(x)[0])
        P = np.array(rows)  # (nbin + 1, m): depth (ppm) per unit normalised flux
        r = res[:, good] * 1e6  # residuals in ppm of the normalised flux
        xw = w - w.mean()
        Wt = 1 / sig
        rec = {"cadence_min": cad, "n": m, "quoted_white_err": float(A["white_err"]),
               "quoted_median_bin_err": float(np.median(sig))}
        rng = np.random.default_rng(7)
        for bmin in (5, 15, 30):
            block = max(1, int(round(bmin / cad)))
            nb = int(np.ceil(m / block))
            D = np.empty((NBOOT, res.shape[0]))
            for k in range(NBOOT):
                st = rng.integers(0, m - block + 1, nb)
                ii = (st[:, None] + np.arange(block)[None, :]).ravel()[:m]
                D[k] = np.einsum("ij,ij->i", P, r[:, ii]) * 1e-6
            D *= 1e6 / 1e6
            spec = D[:, :-1]
            slopes = np.array([np.polyfit(xw, s, 1, w=Wt)[0] for s in spec])
            e = {"block_ints": block, "slope_err": float(slopes.std()), "white_err": float(D[:, -1].std()),
                 "median_bin_err": float(np.median(spec.std(axis=0))), "offset_err": float(spec.mean(axis=1).std())}
            for nm, (a, b) in bands.items():
                inb = (w >= a) & (w < b)
                amp = spec[:, inb].mean(axis=1) - spec[:, np.logical_not(inb)].mean(axis=1)
                e[f"{nm}_band_err"] = float(amp.std())
                e[f"{nm}_nbins"] = int(inb.sum())
            rec[f"{bmin}min"] = e
        out[label] = rec
        print(label, json.dumps(rec, default=lambda v: round(float(v), 2)))
    json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
