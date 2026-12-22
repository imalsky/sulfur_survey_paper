"""Label error of each SOSS visit's shipped Stage 3 spectrum, by a direct scan of constant offsets against the host's stellar model, both orders.

The scan shares no code with exoTEDRF. Expected from the sign error: minus twice the shift exoTEDRF logged.
"""
import glob
import re
import tomllib
from pathlib import Path

import h5py
import numpy as np
from scipy.ndimage import gaussian_filter1d as gf

P = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
CFG = tomllib.loads((P / "code/reduction_pipeline/targets.toml").read_text())
d = np.load("/home/imalsky/VULCAN_Project/vulcan-retrieval/data/stellar/phoenix_bt_settl_m00.npz")
T, G, W, FL = (d[k] for k in ("teff_k", "logg", "wl_um", "flux"))
grid = np.arange(0.55, 3.3, 1e-4)
SCAN = np.arange(-4, 4.001, 0.05)  # nm


def peak(w, s, model, edge=60):
    """Offset (nm) of the largest correlation, and that correlation, with the value at zero offset."""
    def hp(y):
        return np.log(y) - gf(np.log(y), 12)
    a = hp(s)[edge:-edge]
    a = np.clip(a, -5 * a.std(), 5 * a.std())
    c = np.array([np.corrcoef(a, hp(np.interp(w + 1e-3 * o, grid, model))[edge:-edge])[0, 1] for o in SCAN])
    k = c.argmax()
    q = np.polyfit(SCAN[k - 3:k + 4], c[k - 3:k + 4], 2) if 3 <= k < len(SCAN) - 3 else [np.nan] * 3
    return -q[1] / (2 * q[0]), c[k], c[np.argmin(abs(SCAN))]


for t in ("WASP-39b", "WASP-96b", "WASP-107b", "TOI-1130b", "HAT-P-12b", "WASP-166b"):
    n = f"{t}_SOSS"
    R = P / "data/inhouse_reductions" / n
    log = (R / "logs/soss_secondpass_3.log").read_text()
    applied = 1e3 * float(re.findall(r"wavelength shift of (\S+)um", log)[-1])
    i, j = np.argmin(abs(T - CFG[n]["teff"])), np.argmin(abs(G - CFG[n]["logg"]))
    for det in ("order1", "order2"):
        f = sorted(glob.glob(str(R / det / "Stage3/*/ap0_bg0/*SpecData.h5")))
        if not f:
            continue
        with h5py.File(f[-1]) as h:
            w = h["wave_1d"][:]
            F = np.where(h["optmask"][:] > 0, np.nan, h["optspec"][:])[..., 0]
        if det == "order2":
            k = (w > 0.62) & (w < 0.9)
            w, F = w[k], F[:, k]
        s = np.nanmedian(F, 0)
        ok = np.isfinite(s) & (s > 0)
        s = np.interp(w, w[ok], s[ok])
        out = []
        for a, b in ((0, 1), (0, .5), (.5, 1)):
            q = slice(int(a * w.size), int(b * w.size))
            m = gf(np.interp(grid, W, FL[i, j]), 8.0 if det == "order1" else 5.0)
            out.append(peak(w[q], s[q], m))
        print(f"{t:10s} {det} applied {applied:+.2f}, expected to add {-2 * applied:+.2f} nm | scan {out[0][0]:+.2f} nm "
              f"(r {out[0][2]:.2f} -> {out[0][1]:.2f}); blue half {out[1][0]:+.2f} ({out[1][1]:.2f}), red half {out[2][0]:+.2f} ({out[2][1]:.2f})")
