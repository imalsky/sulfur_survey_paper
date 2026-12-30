"""HD 209458b F444W: does the pinning of Xue's reference onto our columns move the offset? Production depths vs
(a) the pinned reference (pass bar), (b) Xue's table taken on the polynomial map (nominal wavelengths, interpolated
onto our bin centres)."""
import numpy as np, pandas as pd
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
b = pd.read_csv(f"{P}/scratch/depth_offsets/nircam/bins_HD209458b_F444W.csv")
x = pd.read_csv(f"{P}/records/published_spectra/pass_bar_references/HD209458b/F444W_Xue.csv")
pin = pd.read_csv(f"{P}/records/published_spectra/pass_bar_references/HD209458b/F444W_Xue_pinned.csv")
dx = x["rp/rs"].to_numpy() ** 2 * 1e6
def off(d, e):
    s = np.hypot(b.e_ours, e); w = 1 / s**2; m = np.sum(w * (b.d_ours - d)) / np.sum(w)
    return m, np.sqrt(np.sum(w * (b.d_ours - d - m) ** 2) / (len(d) - 1) / np.sum(w))
print("pinned (pass bar): %+.1f +- %.1f" % off(b.d_pub, b.e_pub))
for k in range(len(b)):
    pass
d_int = np.interp(b.wave, x.wave, dx)
print("Xue on polynomial map, interpolated to our centres: %+.1f +- %.1f" % off(d_int, b.e_pub))
print("same, Xue nominal centres matched index-for-index (no interpolation): %+.1f +- %.1f" % off(dx[:len(b)], b.e_pub))
print("pinned minus nominal mean centre shift (nm): %.1f" % (1e3 * np.mean(pin.wave - x.wave[:len(pin)])))
