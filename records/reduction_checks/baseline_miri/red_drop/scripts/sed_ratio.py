"""Out-of-transit stellar count spectra (our Stage 3, background subtracted) of WASP-39 over HAT-P-12 and WASP-80,
normalised over 8.0-9.5 um, by 0.25 um bin; with the photosphere ratio (blackbodies at the hosts' Teff) for scale.
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lcfit import PAPER, VISITS, orbit

teff = {"W39": 5485, "H12": 4650, "W80": 4143}
spec = {}
for k, v in VISITS.items():
    fn = glob.glob(f"{PAPER}/data/inhouse_reductions/{v['target']}/mirimage/Stage3/*/ap5_bg11/*SpecData.h5")[0]
    with h5py.File(fn, "r") as f:
        op = f["optspec"][:].astype(float)
        t = f["time"][:]
        w = f["wave_1d"][:].astype(float)
        sk = f["skylev"][:].astype(float)
    o = orbit(k)
    oot = (t < o["t0"] - 0.1) & ((t - t[0]) * 1440 > 60)
    spec[k] = (w, np.nanmedian(op[oot], 0), np.nanmedian(sk[oot], 0) * 11)
edges = np.arange(7.0, 12.01, 0.25)


def bb(lam, T):
    """Planck spectrum shape for wavelength lam (um) and temperature T (K), up to a constant."""
    x = 14387.77 / (lam * T)
    return 1 / (lam**5 * (np.exp(x) - 1))


def binned(k):
    """Summed star counts and background of a visit in each 0.25 um bin."""
    w, s, b = spec[k]
    return np.array([s[(w >= a) & (w < c)].sum() for a, c in zip(edges[:-1], edges[1:])]), np.array(
        [b[(w >= a) & (w < c)].sum() for a, c in zip(edges[:-1], edges[1:])]
    )


cen = 0.5 * (edges[1:] + edges[:-1])
norm = (cen > 8.0) & (cen < 9.5)
s39, b39 = binned("W39")
print("bin_um  W39/H12  BBratio  excess%   W39/W80  BBratio  excess%   B/F(W39) B/F(H12) B/F(W80)")
out = {}
for k in ["H12", "W80"]:
    s, b = binned(k)
    r = s39 / s
    r /= np.mean(r[norm])
    bbr = bb(cen, teff["W39"]) / bb(cen, teff[k])
    bbr /= np.mean(bbr[norm])
    out[k] = (r, bbr, b / s)
for i, c in enumerate(cen):
    print(
        f"{c:6.3f}  {out['H12'][0][i]:.4f}  {out['H12'][1][i]:.4f}  "
        f"{100 * (out['H12'][0][i] / out['H12'][1][i] - 1):+6.2f}   "
        f"{out['W80'][0][i]:.4f}  {out['W80'][1][i]:.4f}  {100 * (out['W80'][0][i] / out['W80'][1][i] - 1):+6.2f}   "
        f"{b39[i] / s39[i]:6.2f} {out['H12'][2][i]:6.2f} {out['W80'][2][i]:6.2f}"
    )
