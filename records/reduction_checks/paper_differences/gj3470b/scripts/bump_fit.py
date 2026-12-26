"""GJ 3470b F444W: the 4 um bump of each extraction arm, fitted on the paper's 72 bins (trend linear, orbit ours).

Bump: mean depth at 3.93-4.13 um minus that at 3.83-3.93 and 4.13-4.20 um. The change of an arm against its control is
paired: both light curves are divided, and the errors come from a block bootstrap with the same blocks in every bin.
Needs the spectra of run_f444w.sh, made with ITEM of the F444W scripts set to a work folder.

usage: bump_fit.py NPROC
"""

import glob
import sys
from multiprocessing import Pool
from pathlib import Path

import batman
import numpy as np
import xarray as xr

sys.path.insert(
    0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f444w_slope"
)
import f444w_fit as W  # noqa: E402  (needs the path above)
import fitlib as F4  # noqa: E402


def weights(e):
    """Return the weight of each bin in the bump, for the errors ``e``."""
    i = (W.WM > 3.93) & (W.WM < 4.13)
    o = ((W.WM > 3.83) & (W.WM < 3.93)) | ((W.WM > 4.13) & (W.WM < 4.2))
    w = 1 / e**2
    return np.where(i, w, 0) / w[i].sum() - np.where(o, w, 0) / w[o].sum()


def main() -> None:
    """Fit every arm and print its bump."""
    z = [np.load(f) for f in sorted(glob.glob(str(W.ITEM / "spectra/f444w/seg*.npz")))]
    t = np.concatenate([a["time"] for a in z]) + 2400000.5
    d = xr.open_dataset(
        sorted(glob.glob(f"{F4.TOP}/nrcalong/Stage3/S3_2026-12-24*/ap5_bg15/*SpecData.h5"))[-1], engine="h5netcdf"
    )
    wave, xs = d.wave_1d.values, d.x.values
    d.close()
    assert xs[0] == 738 and len(xs) == 1262 and len(t) == F4.NINT
    o, K = F4.OURS_ORBIT, W.K
    _, dp, ep = F4.reference()
    wt = weights(ep)
    print(f"published bump {wt @ dp:+.0f} +- {np.sqrt((wt**2 * ep**2).sum()):.0f} ppm")
    arms = sorted(k for k in z[0].files if k.endswith(("_box", "_opt")))
    lcs = {}
    for a in arms:
        s, e = (np.concatenate([q[a + x] for q in z]) for x in ("", "e"))
        lcs[a] = W.bins(s, e, wave, True)
    n = int(K.sum())
    L = 20
    rng = np.random.default_rng(4)
    tl = (t - t[K].mean())[K]
    idx = [(rng.integers(0, n - L + 1, int(np.ceil(n / L)))[:, None] + np.arange(L)).ravel()[:n] for _ in range(500)]
    X = []
    for ch in range(W.NB):
        p = batman.TransitParams()
        p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = (
            o["t0"],
            o["per"],
            o["a"],
            o["inc"],
            0,
            90,
            0.077,
            "quadratic",
            list(W.U["ourLD"][ch]),
        )
        X.append(np.column_stack([np.ones(n), tl, -((1 - batman.TransitModel(p, t).light_curve(p)) / 0.077**2)[K]]))
    P = [np.linalg.pinv(x) for x in X]
    out = {"wave": W.WM, "d_pub": dp, "e_pub": ep}
    with Pool(int(sys.argv[1])) as pool:
        for a, (fl, el) in lcs.items():
            lc = {"t": t, "flux": fl, "err": el, "y": np.zeros(len(t)), "sy": np.zeros(len(t))}
            line = f"{a:14s}"
            for ld, u in W.U.items():
                r = np.array(pool.map(W.fit_one, [(lc, ch, u[ch]) for ch in range(W.NB)]))
                dd, ee = r[:, 0] ** 2 * 1e6, 2 * r[:, 0] * r[:, 1] * 1e6
                out[f"{a}_{ld}"], out[f"{a}_{ld}_e"] = dd, ee
                line += f" | {ld} bump {wt @ dd:+5.0f} +- {np.sqrt((wt**2 * ee**2).sum()):.0f}"
            c = lcs["ctrl_" + a.rsplit("_", 1)[1]][0]
            q = np.nan_to_num(
                ((fl / np.nanmedian(fl, 1, keepdims=True)) / (c / np.nanmedian(c, 1, keepdims=True)))[:, K], nan=1.0
            )
            co = np.array([P[i] @ q[i] for i in range(W.NB)])
            res = [q[i] - X[i] @ co[i] for i in range(W.NB)]
            bs = [wt @ np.array([P[i][2] @ (X[i] @ co[i] + res[i][j]) for i in range(W.NB)]) * 1e6 for j in idx]
            print(line, f"| change against ctrl {wt @ co[:, 2] * 1e6:+.0f} +- {np.std(bs):.0f}", flush=True)
    np.savez(W.ITEM / "bump_fit.npz", **out)


if __name__ == "__main__":
    main()
