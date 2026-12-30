"""Step 5: Fu et al. 2024 analysis A (corrected for nightside and unocculted spots) against Zhang et al. 2025 and ours.

Fu's 0.0196 um bins are averaged onto Zhang's 50 nm bins with overlap weights. The chromatic part of Fu's two
corrections inside F444W is computed from their stated recipe (Kipping & Tinetti 2010 eq. 4 with a 1011 K
blackbody nightside; spot dilution with 4250 K spots, 1 % dimming) with blackbodies for the star (5052 K).
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib import PAPER, bar_slope, fixed_slope  # noqa: E402

OUT = str(Path(__file__).resolve().parent / "logs")
fu = pd.read_csv(f"{PAPER}/records/published_spectra/pass_bar_references/HD189733b/F444W_Fu.csv")
base = pd.read_csv(f"{OUT}/s1_baseline.csv")
wave = base.wave.to_numpy()
lo, hi = wave - 0.025, wave + 0.025
d_fu = (fu["rp/rs"] ** 2).to_numpy() * 1e6
e_fu = (2 * fu["rp/rs"] * 0.5 * (fu["rp/rs_err_low"] + fu["rp/rs_err_hih"])).to_numpy() * 1e6
print("Fu bins: %.4f - %.4f um, %d" % (fu.wave_low.min(), fu.wave_hig.max(), len(fu)))
db, eb, cov = [], [], []
for a, b in zip(lo, hi):
    ov = np.clip(np.minimum(fu.wave_hig, b) - np.maximum(fu.wave_low, a), 0, None).to_numpy()
    w = ov / (fu.wave_hig - fu.wave_low).to_numpy()
    cov.append(ov.sum() / (b - a))
    db.append(np.sum(ov * d_fu) / ov.sum())
    eb.append(np.sqrt(np.sum((ov * e_fu) ** 2)) / ov.sum() * np.sqrt(1 / max(np.max(w), 1e-9)))
db, eb, cov = np.array(db), np.array(eb), np.array(cov)
print("coverage of each 50 nm bin by Fu bins: min %.3f" % cov.min())
d_z, e_z = base.d_pub.to_numpy(), base.e_pub.to_numpy()
s = bar_slope(wave, db, eb, d_z, e_z)
print(
    "Fu (rebinned) - Zhang: offset %+.1f ppm, slope %+.1f +- %.1f (scaled) ppm/um = %.2f, chi2dof %.3f"
    % (s["offset"], s["slope"], s["slope_err_scaled"], s["n_sigma"], s["chi2dof"])
)
print(
    "   same with the pass bar's weights of ours-Zhang: slope %+.1f ppm/um"
    % fixed_slope(wave, db - d_z, base.sigma_bar.to_numpy())
)
s2 = bar_slope(wave, base.d_emcee.to_numpy(), base.e_emcee.to_numpy(), db, eb)
print(
    "ours (emcee) - Fu (rebinned): offset %+.1f ppm, slope %+.1f +- %.1f (scaled) ppm/um = %.2f, chi2dof %.3f"
    % (s2["offset"], s2["slope"], s2["slope_err_scaled"], s2["n_sigma"], s2["chi2dof"])
)

# Fu's corrections, chromatic part, blackbodies
h, c, k = 6.62607015e-34, 2.99792458e8, 1.380649e-23


def B(lam_um, T):
    """Planck function in wavelength (um), unnormalised."""
    lam = lam_um * 1e-6
    return 1 / lam**5 / np.expm1(h * c / (lam * k * T))


lam = np.linspace(3.9, 4.95, 200)
D = 0.0244
ns = D * B(lam, 1011) / B(lam, 5052)  # nightside to star flux ratio, times (Rp/Rs)^2
night = D * ns * 1e6  # depth added by the correction D (1 + ratio) - D, ppm
cs = B(lam, 4250) / B(lam, 5052)
f = 0.01 / (1 - B(0.6, 4250) / B(0.6, 5052))  # coverage giving 1 % dimming at 0.6 um
spot = -D * f * (1 - cs) * 1e6  # depth change D (1 - f (1 - c)) - D, ppm
for name, corr in (("nightside", night), ("unocculted spots", spot), ("both", night + spot)):
    cb = np.array([corr[(lam >= a) & (lam < b)].mean() for a, b in zip(lo, hi)])
    print(
        f"Fu correction {name:17s}: mean {cb.mean():+7.1f} ppm, slope with bar weights "
        f"{fixed_slope(wave, cb, base.sigma_bar.to_numpy()):+6.1f} ppm/um, 3.925-4.925 um change {cb[-1] - cb[0]:+.1f}"
    )
    if name == "both":
        s3 = bar_slope(wave, db - cb, eb, d_z, e_z)
        print(
            "Fu with both corrections removed - Zhang: slope %+.1f +- %.1f = %.2f"
            % (s3["slope"], s3["slope_err_scaled"], s3["n_sigma"])
        )
        s4 = bar_slope(wave, base.d_emcee.to_numpy(), base.e_emcee.to_numpy(), db - cb, eb)
        print(
            "ours - (Fu with corrections removed): offset %+.1f, slope %+.1f +- %.1f = %.2f"
            % (s4["offset"], s4["slope"], s4["slope_err_scaled"], s4["n_sigma"])
        )
pd.DataFrame({"wave": wave, "d_fu_rebinned": db, "e_fu_rebinned": eb, "d_zhang": d_z, "d_ours": base.d_emcee}).to_csv(
    f"{OUT}/s5_fu.csv", index=False
)
