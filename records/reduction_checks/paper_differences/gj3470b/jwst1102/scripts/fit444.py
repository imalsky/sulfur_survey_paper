"""Fit the F444W arms (spectra/f444w) on the 72 published bins with the F444W slope record's fitlib (our orbit and
clip, linear trend; their LD file read as Kipping q, and ours), bar slope against Table 4, paired change against ctrl
(moving-block bootstrap, L 20, same blocks in all channels), mean depth change, error ratio to Table 4.
usage: f444w_fit.py NPROC"""
import glob
import sys
from multiprocessing import Pool
from pathlib import Path

import batman
import numpy as np
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f444w_slope")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item2/scripts")
import fitlib as F4  # noqa: E402

ITEM = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e")
EDGES = np.loadtxt(f"{F4.TOP}/nrcalong/bins_pub.txt")
WM = EDGES.mean(1)
NB = len(WM)
U = {"theirLD": F4.q_to_u(F4.their_ld_file()), "ourLD": F4.load()["ld_quad"]}
K = F4.keep_mask(F4.OUR_CLIP)


def bins(spec, err, wave, frac):
    mid = 0.5 * (wave[1:] + wave[:-1])
    lo_e = np.concatenate([[wave[0] - (mid[0] - wave[0])], mid])
    hi_e = np.concatenate([mid, [wave[-1] + (wave[-1] - mid[-1])]])
    fl, el = [], []
    for lo, hi in EDGES:
        if frac:
            fr = np.clip((np.minimum(hi, hi_e) - np.maximum(lo, lo_e)) / (hi_e - lo_e), 0, 1)
            i = np.nonzero(fr > 0)[0]
            w = fr[i]
        else:
            i = np.nonzero((wave >= lo) & (wave < hi))[0]
            w = np.ones(len(i))
        fl.append(np.nansum(spec[:, i] * w, axis=1) / w.sum())
        el.append(np.sqrt(np.nansum((err[:, i] * w) ** 2, axis=1)) / w.sum())
    return np.array(fl), np.array(el)


def fit_one(a):
    lc, ch, u = a
    v = F4.Fitter(lc, ch, u).fit()
    return v["rp"], v["rp_err"]


def main():
    nproc = int(sys.argv[1])
    z = [np.load(f) for f in sorted(glob.glob(str(ITEM / "spectra" / "j1102_444" / "seg*.npz")))]
    d = xr.open_dataset(glob.glob(f"{F4.TOP}/nrcalong/Stage3/*/ap5_bg15/*SpecData.h5")[0], engine="h5netcdf")
    wave, tprod, xs = d.wave_1d.values, d.time.values, d.x.values
    d.close()
    t = np.concatenate([a["time"] for a in z]) + 2400000.5
    assert len(t) == F4.NINT and np.max(np.abs(t - tprod)) < 1e-6, (len(t), F4.NINT)
    assert xs[0] == 738 and len(xs) == 2000 - 738, (xs[0], len(xs))
    o = F4.OURS_ORBIT
    S = []
    for ch in range(NB):
        p = batman.TransitParams()
        p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], o["per"], o["a"], o["inc"], 0, 90, 0.077, "quadratic", list(U["ourLD"][ch])
        S.append((1 - batman.TransitModel(p, t).light_curve(p)) / 0.077**2)
    S = np.array(S)[:, K]
    _, dp, ep = F4.reference()
    e_prod = F4.production()["e"].to_numpy()
    arms = sorted(k for k in z[0].files if k.endswith(("_box", "_opt")))
    lcs = {}
    for a in arms:
        s = np.concatenate([q[a] for q in z]); e = np.concatenate([q[a + "e"] for q in z])
        for b in (["whole", "frac"] if a.startswith("ctrl") else (["frac"] if a.startswith(("PU", "PG")) else ["whole"])):
            lcs[(a, b)] = bins(s, e, wave, b == "frac")
    rng = np.random.default_rng(4)
    tl = (t - t[K].mean())[K]
    n = K.sum(); L = 20; nblk = int(np.ceil(n / L))
    X = [np.column_stack([np.ones(n), tl, -S[ch]]) for ch in range(NB)]
    pinv = [np.linalg.pinv(x) for x in X]
    xw = WM - WM.mean()
    idxs = [(rng.integers(0, n - L + 1, nblk)[:, None] + np.arange(L)[None]).ravel()[:n] for _ in range(300)]

    def paired(fl, fb):
        r = (fl / np.nanmedian(fl, 1, keepdims=True)) / (fb / np.nanmedian(fb, 1, keepdims=True))
        r = np.nan_to_num(r[:, K], nan=1.0)
        co = np.array([pinv[c] @ r[c] for c in range(NB)])
        res = np.array([r[c] - X[c] @ co[c] for c in range(NB)])
        bs = [np.polyfit(xw, np.array([(pinv[c] @ (X[c] @ co[c] + res[c][i]))[2] for c in range(NB)]) * 1e6, 1)[0] for i in idxs]
        return np.polyfit(xw, co[:, 2] * 1e6, 1)[0], np.std(bs), co[:, 2].mean() * 1e6

    lines = ["F444W; slopes ppm/um; bar vs Table 4 (production errors held); paired vs ctrl same binning (block bootstrap L 20)"]
    with Pool(nproc) as pool:
        for ldn, u in U.items():
            lines += ["", f"== {ldn}"]
            for (a, b), (fl, el) in sorted(lcs.items()):
                lc = {"t": t, "flux": fl, "err": el, "y": np.zeros(len(t)), "sy": np.zeros(len(t))}
                r = np.array(pool.map(fit_one, [(lc, ch, u[ch]) for ch in range(NB)]))
                dd, ee = r[:, 0] ** 2 * 1e6, 2 * r[:, 0] * r[:, 1] * 1e6
                bar = F4.bar_slope(WM, dd, e_prod, dp, ep)
                ps, pe, pm = (0.0, 0.0, 0.0) if a.startswith("ctrl") else paired(fl, lcs[("ctrl_" + a.rsplit("_", 1)[1], b)][0])
                lines.append(f"{a + '|' + b:22s} bar {bar['slope']:+7.1f} +- {bar['slope_err_scaled']:5.1f} ({bar['n_sigma']:.2f}) | "
                             f"paired {ps:+7.1f} +- {pe:5.1f} mean {pm:+6.1f} | err {np.median(ee) / np.median(ep):.2f}")
                print(lines[-1], flush=True)
    (ITEM / "logs" / "j1102_444_fit.log").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
