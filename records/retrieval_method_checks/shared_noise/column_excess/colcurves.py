"""Average each visit's Stage 3 column spectra over time points: writes col_<visit>.npz (flux [column, point], raw electrons)."""
import glob, sys, h5py, numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/covariance")
import lib
D, OUT = lib.DATA, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/excess/"
for p in sys.argv[1:]:
    v = p + "_F322W2"
    epf, clips = lib.settings(v)
    h = h5py.File(glob.glob(f"{D}/{v}/nrcalong/Stage3/**/*SpecData.h5", recursive=True)[0])
    L = h5py.File(glob.glob(f"{D}/{v}/nrcalong/Stage4_sci/*/ap*/*LCData.h5")[0])
    t = L["time"][:] - float(epf["time_offset"]); nt = len(t)
    navg = max(1, round(15 * 2.08 / (np.median(np.diff(t)) * 86400)))
    keep = np.ones(nt, bool)
    for a, b in clips: keep[a:b] = False
    runs = np.split(np.flatnonzero(keep), np.flatnonzero(np.diff(np.flatnonzero(keep)) > 1) + 1)
    pts = np.concatenate([r[: len(r) // navg * navg].reshape(-1, navg) for r in runs])
    seg = np.concatenate([np.full(len(r) // navg, k) for k, r in enumerate(runs)])
    f = h["optspec"][:].astype(float); s = h["stdspec"][:].astype(float); bad = h["optmask"][:].astype(bool)
    print(p, "masked fraction", bad.mean(), "navg", navg, "points", len(pts), "finite", np.isfinite(f).mean(), flush=True)
    f[bad] = np.nan
    med = np.nanmedian(f, axis=0)
    # clip isolated outliers in time per column against a running mean of the column's neighbours
    F = np.stack([np.nanmean(f[:, i:i + 200][pts], axis=1) for i in range(0, f.shape[1], 200)], 0) if False else np.concatenate([np.nanmean(f[:, i:i + 200][pts], axis=1) for i in range(0, f.shape[1], 200)], axis=1).T
    sd1 = np.nanstd(np.diff(f[keep], axis=0), axis=0) / np.sqrt(2)
    S = np.concatenate([np.nanmean(s[:, i:i + 200][pts], axis=1) for i in range(0, f.shape[1], 200)], axis=1).T
    ld = L["exotic-ld_quad"][:]
    np.savez(OUT + f"col_{p}.npz", F=F.astype(np.float64), S=S.astype(np.float32), wave=h["wave_1d"][:], x=h["x"][:], t_int=t[pts], seg=seg, sd=sd1, ld=ld, lo=L["wave_low"][:], hi=L["wave_hi"][:], t0start=t[np.flatnonzero(keep)[0]], navg=navg, medflux=h["medflux"][:])
    # check: summed columns against Stage 4
    lc = np.where(L["mask"][:].astype(bool), np.nan, L["data"][:]); w = h["wave_1d"][:]
    for b in (5, 30):
        c = (w >= L["wave_low"][b]) & (w < L["wave_hi"][b]); a = np.nansum(F[c], 0); q = np.nanmean(lc[b][pts], 1)
        print("  bin", b, "columns", c.sum(), "ratio rms", (a / a.mean() / (q / q.mean()) - 1).std(), flush=True)
