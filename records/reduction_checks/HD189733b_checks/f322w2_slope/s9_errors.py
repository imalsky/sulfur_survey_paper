"""Step 4: the median check after removing the fitted line, and where our errors (1.22 x Zhang's) come from.

- Production: emcee errors (scatter_mult free) over Zhang's; the same divided by scatter_mult (the photon-noise
  errors of our light curves); least-squares errors with and without the chi2 rescaling.
- Noise shared across wavelength (1/f read noise runs along the dispersion direction; Zhang et al. 2025 subtract
  the row median of columns 1894-2044, we do not): residuals of the baseline fits, their leave-one-out mean over all
  channels and over the channels of the same amplifier (columns 0-511, 512-1023, 1024-1535, 1536-2047 by Eureka!'s
  polynomial map), the share of each channel's residual variance they carry, and refits with that series as a
  free regressor (a common-mode stand-in for a cleaner extraction; Fu et al. 2024 analysis A does the amplifier
  version). Neither is Zhang's stated method.
"""

from pathlib import Path
import sys
from multiprocessing import get_context

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib322 import LOGS, Fitter, bar, fit_all, line, load  # noqa: E402

base = pd.read_csv(f"{LOGS}/s1_baseline.csv")
wave, d0, e0 = base.wave.to_numpy(), base.d_lsq.to_numpy(), base.e_emcee.to_numpy()
dp, ep = base.d_pub.to_numpy(), base.e_pub.to_numpy()
lc = load()

s = bar(wave, base.d_emcee.to_numpy(), e0, dp, ep)
print(
    "production: median |resid| %.3f; after removing the fitted line %.3f; fraction > 2 sigma %.3f"
    % (s["med_abs"], s["med_abs_after_line"], s["frac2"])
)
sm = base.scatter_mult.to_numpy()
print(
    "median error ratio ours / Zhang: emcee %.3f; emcee / scatter_mult %.3f; LSQ scaled %.3f; LSQ unscaled %.3f"
    % (np.median(e0 / ep), np.median(e0 / sm / ep), np.median(base.e_lsq / ep), np.median(base.e_lsq_unscaled / ep))
)
print(
    "scatter_mult: median %.3f (%.3f-%.3f); sqrt(LSQ reduced chi2): median %.3f"
    % (np.median(sm), sm.min(), sm.max(), np.median(np.sqrt(base.redchi)))
)
print(
    "Zhang's errors imply a per-point scatter of %.2f x our photon noise if both fits weigh the same points"
    % np.median(np.median(sm) / (e0 / ep))
)


def resid_one(i):
    """Normalised residual series of channel i from the baseline fit (all points finite here)."""
    F = Fitter(lc["t"], lc["flux"][i], lc["err"][i], lc["ld_quad"][i])
    v = F.fit()
    return F.f / F.model(v) - 1, F.e


with get_context("fork").Pool(31) as pool:
    out = pool.map(resid_one, range(len(wave)))
R = np.array([o[0] for o in out])
E = np.array([o[1] for o in out])
n = len(wave)
col = 1571 + 1000 * (wave - 3.9269) / 0.98117  # inverse of Eureka!'s F322W2 polynomial near its centre
amp = np.clip((col // 512).astype(int), 0, 3)
for a in range(4):  # a channel alone on its amplifier joins the next one
    if np.sum(amp == a) == 1:
        amp[amp == a] = a - 1 if a > 0 else a + 1
print("amplifier of each channel:", amp.tolist())
W = 1 / np.median(E, axis=1) ** 2
cm_all = np.array([np.sum(np.delete(W[:, None] * R, i, 0), 0) / np.sum(np.delete(W, i)) for i in range(n)])
cm_amp = []
for i in range(n):
    m = (amp == amp[i]) & (np.arange(n) != i)
    cm_amp.append(np.sum(W[m, None] * R[m], 0) / np.sum(W[m]))
cm_amp = np.array(cm_amp)
rows = []
for i in range(n):
    rms = np.std(R[i])
    phot = np.median(E[i])
    out_i = {"wave": wave[i], "amp": amp[i], "rms_over_err": rms / phot}
    for name, cm in (("all", cm_all[i]), ("amp", cm_amp[i])):
        k = np.dot(R[i], cm) / np.dot(cm, cm)
        out_i[f"k_{name}"] = k
        out_i[f"rms_after_{name}_over_err"] = np.std(R[i] - k * cm) / phot
        out_i[f"corr_{name}"] = np.corrcoef(R[i], cm)[0, 1]
    rows.append(out_i)
tab = pd.DataFrame(rows)
print(tab.round(3).to_string())
print(
    "median rms/err: before %.3f, after all-channel common mode %.3f, after amplifier common mode %.3f"
    % (tab.rms_over_err.median(), tab.rms_after_all_over_err.median(), tab.rms_after_amp_over_err.median())
)
wr = np.sum(W[:, None] * R, 0) / np.sum(W)
print(
    "weighted mean residual of all channels: rms %.0f ppm against %.0f ppm if independent"
    % (np.std(wr) * 1e6, 1e6 / np.sqrt(np.sum(W)))
)

for name, cm in (
    ("all-channel common mode (leave-one-out)", cm_all),
    ("amplifier common mode (leave-one-out)", cm_amp),
):
    r = fit_all(lc, common=cm)
    d, e = r.depth.to_numpy(), r.depth_err.to_numpy()
    s2 = bar(wave, d, e, dp, ep)
    print(
        line(
            name,
            wave,
            d,
            d0,
            e0,
            dp,
            ep,
            f"; own errors: ratio to Zhang {np.median(e / ep):.3f}, slope "
            f"{s2['slope']:+.1f} +- {s2['slope_err_scaled']:.1f} ({s2['n_sigma']:.2f}), median {s2['med_abs']:.3f}",
        ),
        flush=True,
    )
tab.to_csv(f"{LOGS}/s9_errors.csv", index=False)
