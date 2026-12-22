"""Fit every arm of spectra/<TAG> on the 100 published bins and score it.

Per arm: Eureka!-style whole-pixel bins (arms ctrl, A_*, E5) or Pegasus fractional-pixel bins (PG*, and ctrl again
as the paired control of the PG arms); fitlib.Fitter (our orbit and clip, linear trend) with their LD (file read as
Kipping q) and ours. Columns:
  bar      ours-minus-Table 3 slope (compare.py statistics, production errors held) and n sigma
  paired   slope of the depth change against ctrl (same binning), error from a moving-block bootstrap of the
           light-curve ratio residuals (blocks of 20 integrations, same blocks in all channels, 300 draws)
  fig7     slope of box7(arm) minus the Fig. 7 Pegasus curve and minus the Fig. 7 Eureka! curve (ppm/um)
  vsE5     mean |depth - E5 depth| after the mean offset and chi2/dof with the two arms' errors (paper: Pegasus vs
           Eureka! 28 ppm, 0.13; beatty.txt:1596-1602)
  err      median depth error / median Table 3 e_Depth
usage: fit3.py TAG NPROC [ARM ...]
"""

import glob
import sys
from multiprocessing import Pool
from pathlib import Path

import batman
import numpy as np
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item2/scripts")
import fitlib as F  # noqa: E402
from fit_arms import frac_pixel_bin, whole_pixel_bin  # noqa: E402

ITEM = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e")
EDGES = np.loadtxt(f"{F.TOP}/nrcalong/bins_pub.txt")
WM = EDGES.mean(1)
U = {"theirLD": F.q_to_u(F.their_ld_file()), "ourLD": F.load()["ld_quad"]}
K = F.keep_mask(F.OUR_CLIP)


def fit_one(a):
    lc, ch, u = a
    v = F.Fitter(lc, ch, u).fit()
    return v["rp"], v["rp_err"]


def shapes(t):
    o = F.OURS_ORBIT
    out = []
    for ch in range(100):
        p = batman.TransitParams()
        p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], o["per"], o["a"], o["inc"], 0, 90, 0.077, "quadratic", list(U["ourLD"][ch])
        m = batman.TransitModel(p, t).light_curve(p)
        out.append((1 - m) / 0.077**2)
    return np.array(out)[:, K]


def paired_boot(fl, fb, S, t, rng, nb=300, L=20):
    """Paired depth-change slope (ppm/um) of light curves fl vs fb and its moving-block bootstrap error."""
    ratio = (fl / np.nanmedian(fl, 1, keepdims=True)) / (fb / np.nanmedian(fb, 1, keepdims=True))
    ratio = ratio[:, K]
    tl = (t - t[K].mean())[K]
    n = K.sum()
    X = [np.column_stack([np.ones(n), tl, -S[ch]]) for ch in range(100)]
    co = np.array([np.linalg.lstsq(X[ch], np.nan_to_num(ratio[ch], nan=1.0), rcond=None)[0] for ch in range(100)])
    res = np.array([np.nan_to_num(ratio[ch], nan=1.0) - X[ch] @ co[ch] for ch in range(100)])
    x = WM - WM.mean()
    s0 = np.polyfit(x, co[:, 2] * 1e6, 1)[0]
    nblk = int(np.ceil(n / L))
    pinv = [np.linalg.pinv(X[ch]) for ch in range(100)]
    bs = []
    for _ in range(nb):
        idx = (rng.integers(0, n - L + 1, nblk)[:, None] + np.arange(L)[None]).ravel()[:n]
        dd = np.array([(pinv[ch] @ (X[ch] @ co[ch] + res[ch][idx]))[2] for ch in range(100)]) * 1e6
        bs.append(np.polyfit(x, dd, 1)[0])
    return s0, np.std(bs), np.mean(co[:, 2]) * 1e6


def main():
    tag, nproc = sys.argv[1], int(sys.argv[2])
    only = sys.argv[3:]
    files = sorted(glob.glob(str(ITEM / "spectra" / tag / "seg*.npz")))
    assert len(files) == 9, f"{len(files)} segments"
    z = [np.load(f) for f in files]
    d = xr.open_dataset(glob.glob(f"{F.TOP}/nrcalong/Stage3/*/ap9_bg14/*SpecData.h5")[0], engine="h5netcdf")
    wave, tprod = d.wave_1d.values, d.time.values
    d.close()
    t = np.concatenate([a["time"] for a in z]) + 2400000.5
    assert len(t) == F.NINT and np.max(np.abs(t - tprod)) < 1e-6
    arms = sorted(k for k in z[0].files if k.endswith(("_box", "_opt")))
    if only:
        arms = [a for a in arms if a in only or a.startswith("ctrl") or a.startswith("E5")]
    S = shapes(t)
    global E5REF
    e5f = ITEM / "logs" / "fit3_c1535_depths.npy"
    E5REF = np.load(e5f, allow_pickle=True).item() if e5f.exists() and tag != "c1535" else {}
    _, dp, ep = F.reference()
    e_prod = F.production()["e"].to_numpy()
    fig = np.loadtxt(ITEM / "logs" / "fig7_f322w2_curves.csv", delimiter=",", skiprows=1)
    k7 = np.ones(7) / 7
    x7 = fig[:, 0] - fig[:, 0].mean()
    rng = np.random.default_rng(3)
    lcs, res = {}, {}
    for a in arms:
        s = np.concatenate([q[a] for q in z])
        e = np.concatenate([q[a + "e"] for q in z])
        binnings = ["frac"] if a.startswith(("PG", "PU", "PS")) else (["whole", "frac"] if a.startswith("ctrl") else ["whole"])
        for b in binnings:
            fl, el = (frac_pixel_bin if b == "frac" else whole_pixel_bin)(s, e, wave)
            lcs[(a, b)] = (fl, el)
    with Pool(nproc) as pool:
        for (a, b), (fl, el) in lcs.items():
            lc = {"t": t, "flux": fl, "err": el, "y": np.zeros(len(t)), "sy": np.zeros(len(t))}
            for ldn, u in U.items():
                r = np.array(pool.map(fit_one, [(lc, ch, u[ch]) for ch in range(100)]))
                res[(a, b, ldn)] = (r[:, 0] ** 2 * 1e6, 2 * r[:, 0] * r[:, 1] * 1e6)
    np.save(ITEM / "logs" / f"fit3_{tag}_depths.npy", {f"{a}|{b}|{l}": v for (a, b, l), v in res.items()}, allow_pickle=True)
    lines = [f"tag {tag}; slopes ppm/um; bar vs Table 3 (production errors held); paired vs ctrl same binning (block bootstrap L=20)"]
    hdr = f"{'arm|bin|LD':32s} {'bar':>7s} {'+-':>5s} {'nsig':>5s} | {'paired':>7s} {'+-':>5s} {'dmean':>6s} | {'f7Peg':>6s} {'f7Eur':>6s} | {'vsE5|d|':>7s} {'chi2':>5s} | err  | barchi2"
    for ldn in U:
        lines += ["", f"== {ldn}", hdr]
        for (a, b, l), (dd, ee) in sorted(res.items()):
            if l != ldn:
                continue
            bar = F.bar_slope(WM, dd, e_prod, dp, ep)
            fl, _ = lcs[(a, b)]
            if a.startswith("ctrl"):
                ps, pe, pm = 0.0, 0.0, 0.0
            else:
                ctrl = "ctrl_" + a.rsplit("_", 1)[1]
                ps, pe, pm = paired_boot(fl, lcs[(ctrl, b)][0], S, t, rng)
            sm = np.convolve(dd, k7, "valid")
            f7p = np.polyfit(x7, sm - fig[:, 1], 1)[0]
            f7e = np.polyfit(x7, sm - fig[:, 3], 1)[0]
            e5 = res.get(("E5_opt", "whole", ldn))
            if e5 is None:
                e5 = E5REF.get(f"E5_opt|whole|{ldn}")
            if e5 is not None:
                diff = dd - e5[0]
                diff = diff - diff.mean()
                chi = np.sum(diff**2 / (ee**2 + e5[1] ** 2)) / 99
                f5 = f"{np.mean(np.abs(diff)):7.1f} {chi:5.2f}"
            else:
                f5 = f"{'-':>7s} {'-':>5s}"
            lines.append(f"{a + '|' + b + '|' + l:32s} {bar['slope']:+7.1f} {bar['slope_err_scaled']:5.1f} {bar['n_sigma']:5.2f} | "
                         f"{ps:+7.1f} {pe:5.1f} {pm:+6.1f} | {f7p:+6.1f} {f7e:+6.1f} | {f5} | {np.median(ee) / np.median(ep):.2f} | {bar['chi2dof'] * 98:6.1f}")
            print(lines[-1], flush=True)
    (ITEM / "logs" / f"fit3_{tag}.log").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
