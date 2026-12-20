"""Step 3: Fu et al. 2024 analysis A (F322W2_Fu.csv, corrected for nightside and unocculted spots) against Zhang et
al. 2025 and ours, on Zhang's 50 nm bins.

Fu's 19 nm bins are averaged onto Zhang's bins with overlap weights. The chromatic part of Fu's two corrections is
computed from their stated recipe (Kipping & Tinetti 2010 eq. 4 with a 1011 K blackbody nightside; spot dilution
with 4250 K spots and 1 % dimming for the F322W2 visit, Fu et al. 2024 lines 211-213 and 343 of the saved text:
"2.7 and 1 percent ... to F444W and F322W2 spectra respectively") with blackbodies for the star (5052 K).
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib322 import FU, LOGS, bar, fixed_slope  # noqa: E402

fu = pd.read_csv(FU)
base = pd.read_csv(f"{LOGS}/s1_baseline.csv")
wave = base.wave.to_numpy()
lo, hi = base.wave_low.to_numpy(), base.wave_hi.to_numpy()
d_fu = (fu["rp/rs"] ** 2).to_numpy() * 1e6
e_fu = (2 * fu["rp/rs"] * 0.5 * (fu["rp/rs_err_low"] + fu["rp/rs_err_hih"])).to_numpy() * 1e6
print("Fu bins: %.4f - %.4f um, %d; median width %.4f um" % (fu.wave_low.min(), fu.wave_hig.max(), len(fu),
                                                             np.median(fu.wave_hig - fu.wave_low)))
db, eb, cov = [], [], []
for a, b in zip(lo, hi):
    ov = np.clip(np.minimum(fu.wave_hig, b) - np.maximum(fu.wave_low, a), 0, None).to_numpy()
    w = ov / (fu.wave_hig - fu.wave_low).to_numpy()
    cov.append(ov.sum() / (b - a))
    db.append(np.sum(ov * d_fu) / ov.sum())
    # independent bins: error of the overlap-weighted mean, inflated for the partly shared edge bins
    eb.append(np.sqrt(np.sum((ov * e_fu) ** 2)) / ov.sum() * np.sqrt(1 / max(np.max(w), 1e-9)))
db, eb, cov = np.array(db), np.array(eb), np.array(cov)
print("coverage of each 50 nm bin by Fu bins: min %.3f" % cov.min())
d_z, e_z = base.d_pub.to_numpy(), base.e_pub.to_numpy()
d_o, e_o = base.d_emcee.to_numpy(), base.e_emcee.to_numpy()
sig_bar = base.sigma_bar.to_numpy()


def show(name, d1, e1, d2, e2):
    """compare.py statistics of d1 - d2."""
    s = bar(wave, d1, e1, d2, e2)
    print(f"{name:44s} offset {s['offset']:+7.1f} ppm, slope {s['slope']:+6.1f} +- {s['slope_err_scaled']:4.1f} "
          f"(scaled; {s['n_sigma']:.2f}; unscaled {s['slope_err']:.1f}), median {s['med_abs']:.3f}, after line "
          f"{s['med_abs_after_line']:.3f}, chi2dof {s['chi2dof']:.3f}, ratio {s['ratio']:.2f}, "
          f"rms after offset {np.std(d1 - d2 - s['offset']):.1f} ppm")
    return s


show("ours (emcee) - Zhang [production]", d_o, e_o, d_z, e_z)
show("Fu (rebinned, corrected) - Zhang", db, eb, d_z, e_z)
print("   Fu - Zhang with the pass bar's weights of ours - Zhang: slope %+.1f ppm/um" % fixed_slope(wave, db - d_z,
                                                                                               sig_bar))
show("ours (emcee) - Fu (corrected)", d_o, e_o, db, eb)

h, c, k = 6.62607015e-34, 2.99792458e8, 1.380649e-23


def B(lam_um, T):
    """Planck function in wavelength (um), unnormalised."""
    lam = lam_um * 1e-6
    return 1 / lam**5 / np.expm1(h * c / (lam * k * T))


lam = np.linspace(2.39, 4.01, 400)
D = 0.0243
night = D * D * B(lam, 1011) / B(lam, 5052) * 1e6  # depth added by the nightside correction, ppm
f = 0.01 / (1 - B(0.6, 4250) / B(0.6, 5052))  # coverage giving 1 % dimming at 0.6 um
spot = -D * f * (1 - B(lam, 4250) / B(lam, 5052)) * 1e6  # depth change of the spot dilution correction, ppm
corr = {}
for name, cc in (("nightside", night), ("unocculted spots", spot), ("both", night + spot)):
    cb = np.array([cc[(lam >= a) & (lam < b)].mean() for a, b in zip(lo, hi)])
    corr[name] = cb
    print(f"Fu correction {name:17s}: mean {cb.mean():+7.1f} ppm, slope with bar weights "
          f"{fixed_slope(wave, cb, sig_bar):+6.1f} ppm/um, 2.425-3.925 um change {cb[-1] - cb[0]:+.1f}")
fu_raw = db - corr["both"]
show("Fu with corrections removed - Zhang", fu_raw, eb, d_z, e_z)
show("ours (emcee) - Fu with corrections removed", d_o, e_o, fu_raw, eb)
# a 2.7 % dimming (the F444W visit's) as a bound on the spot correction
cb27 = corr["unocculted spots"] * 2.7
show("Fu, corrections removed with 2.7 % dimming - Zhang", db - corr["nightside"] - cb27, eb, d_z, e_z)
# blocks
print("per-bin (ppm, after each pair's weighted offset):")
tab = pd.DataFrame({"wave": wave, "d_fu_rebinned": db, "e_fu_rebinned": eb, "d_fu_uncorrected": fu_raw,
                    "d_zhang": d_z, "e_zhang": e_z, "d_ours": d_o, "e_ours": e_o})
for a_, b_, n_ in ((d_o, d_z, "ours-Z"), (db, d_z, "Fu-Z"), (d_o, db, "ours-Fu")):
    w_ = 1 / sig_bar**2
    tab[n_] = a_ - b_ - np.sum(w_ * (a_ - b_)) / np.sum(w_)
print(tab.round(1).to_string())
print("rms (ppm): ours-Z %.1f, Fu-Z %.1f, ours-Fu %.1f" % tuple(np.std(tab[c_]) for c_ in ("ours-Z", "Fu-Z", "ours-Fu")))
print("correlation of (ours - Zhang) and (Fu - Zhang): %.2f" % np.corrcoef(tab["ours-Z"], tab["Fu-Z"])[0, 1])
tab.to_csv(f"{LOGS}/s5_fu.csv", index=False)
