"""F444W: paired change of each arm between item3's jwst 2.0.1 cache (item3/spectra/f444w) and the jwst 1.10.2 cache
(spectra/j1102_444), same arm, same binning: slope of the depth change on the 72 Table 4 bins, moving-block bootstrap
(L 20, 300 draws, same blocks in all channels), and the mean change. Uses fit444.py's binning, shapes and clip.
usage: cross444.py"""
import glob
import sys

import batman
import numpy as np
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e/scripts")
import fit444 as G  # noqa: E402

F4 = G.F4
A_DIR = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/spectra/f444w"
B_DIR = str(G.ITEM / "spectra" / "j1102_444")


def main():
    za = [np.load(f) for f in sorted(glob.glob(A_DIR + "/seg*.npz"))]
    zb = [np.load(f) for f in sorted(glob.glob(B_DIR + "/seg*.npz"))]
    assert len(za) == len(zb) == 6, (len(za), len(zb))
    d = xr.open_dataset(glob.glob(f"{F4.TOP}/nrcalong/Stage3/*/ap5_bg15/*SpecData.h5")[0], engine="h5netcdf")
    wave = d.wave_1d.values
    d.close()
    t = np.concatenate([a["time"] for a in za]) + 2400000.5
    tb = np.concatenate([a["time"] for a in zb]) + 2400000.5
    assert np.max(np.abs(t - tb)) < 1e-6
    o = F4.OURS_ORBIT
    S = []
    for ch in range(G.NB):
        p = batman.TransitParams()
        p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], o["per"], o["a"], o["inc"], 0, 90, 0.077, "quadratic", list(G.U["theirLD"][ch])
        S.append((1 - batman.TransitModel(p, t).light_curve(p)) / 0.077**2)
    K = G.K
    S = np.array(S)[:, K]
    tl = (t - t[K].mean())[K]
    n = K.sum(); L = 20; nblk = int(np.ceil(n / L))
    X = [np.column_stack([np.ones(n), tl, -S[ch]]) for ch in range(G.NB)]
    pinv = [np.linalg.pinv(x) for x in X]
    xw = G.WM - G.WM.mean()
    rng = np.random.default_rng(9)
    idxs = [(rng.integers(0, n - L + 1, nblk)[:, None] + np.arange(L)[None]).ravel()[:n] for _ in range(300)]
    lines = ["F444W j1102_444 (jwst 1.10.2) minus item3 f444w (jwst 2.0.1): paired depth-change slope ppm/um +- block bootstrap (L 20); mean change ppm"]
    for arm in sorted(k for k in za[0].files if k.endswith(("_box", "_opt")) and k in zb[0].files):
        sa = np.concatenate([q[arm] for q in za]); ea = np.concatenate([q[arm + "e"] for q in za])
        sb = np.concatenate([q[arm] for q in zb]); eb = np.concatenate([q[arm + "e"] for q in zb])
        for b in (["whole", "frac"] if arm.startswith("ctrl") else (["frac"] if arm.startswith(("PU", "PG")) else ["whole"])):
            fa, _ = G.bins(sa, ea, wave, b == "frac")
            fb, _ = G.bins(sb, eb, wave, b == "frac")
            r = (fb / np.nanmedian(fb, 1, keepdims=True)) / (fa / np.nanmedian(fa, 1, keepdims=True))
            r = np.nan_to_num(r[:, K], nan=1.0)
            co = np.array([pinv[c] @ r[c] for c in range(G.NB)])
            res = np.array([r[c] - X[c] @ co[c] for c in range(G.NB)])
            bs = [np.polyfit(xw, np.array([(pinv[c] @ (X[c] @ co[c] + res[c][i]))[2] for c in range(G.NB)]) * 1e6, 1)[0] for i in idxs]
            s = np.polyfit(xw, co[:, 2] * 1e6, 1)[0]
            lines.append(f"{arm + '|' + b:22s} {s:+7.1f} +- {np.std(bs):5.1f} ({abs(s) / np.std(bs):.2f} sigma) mean {co[:, 2].mean() * 1e6:+6.1f}")
            print(lines[-1], flush=True)
    (G.ITEM / "logs" / "cross444.log").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
