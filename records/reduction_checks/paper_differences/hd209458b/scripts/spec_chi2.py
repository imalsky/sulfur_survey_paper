"""Xue et al. 2024 table (Zenodo 10557924 spectra_final.csv): reduced chi-square of each pipeline's spectrum about
the 'bestfit' column (their retrieval best fit to the Eureka! spectrum), for all 69 rows and for the F444W rows
4.00-5.00 um, and the Eureka!/SPARTA error ratio. A well-calibrated error bar gives chi2/n near 1 minus the
retrieval's share of the degrees of freedom (about 9 free parameters, xue24_hd209.txt:302-307 region)."""
import numpy as np
f = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_10557924/spectra_final.csv"
a = np.genfromtxt(f, delimiter=",", skip_header=2)
s0, s1, dE, eE, bf, t0, t1, dS, eS = a.T
dE, eE, dS, eS = dE * 1e4, eE * 1e4, dS * 1e4, eS * 1e4  # percent -> ppm
bf = bf * 1e6
# SPARTA rows are not on the same bins in 3.84-4.00; use rows whose SPARTA bin equals the Eureka bin
same = np.isclose(s0, t0) & np.isclose(s1, t1)
for name, sel in (("all 69", np.ones(len(dE), bool)), ("F444W 4.00-5.00", (s0 >= 4.0 - 1e-9))):
    rE = (dE[sel] - bf[sel]) / eE[sel]
    print(f"{name}: n {sel.sum()}  Eureka chi2/n {np.mean(rE**2):.3f}  (rms of normalized residuals {np.std(rE):.3f}, mean {np.mean(rE):+.2f})")
    ss = sel & same
    rS = (dS[ss] - bf[ss]) / eS[ss]
    off = np.sum((dS[ss] - bf[ss]) / eS[ss]**2) / np.sum(1 / eS[ss]**2)
    rS2 = (dS[ss] - bf[ss] - off) / eS[ss]
    print(f"   SPARTA (same bins n {ss.sum()}) chi2/n {np.mean(rS**2):.3f}; after its weighted offset ({off:+.1f} ppm) {np.mean(rS2**2):.3f};"
          f"  err E/S median {np.median(eE[ss] / eS[ss]):.3f}")
    dd = dE[ss] - dS[ss]
    print(f"   Eureka - SPARTA: mean {np.mean(dd):+.1f} ppm, rms about mean {np.std(dd):.1f} ppm; median sqrt(eE^2+eS^2) {np.median(np.hypot(eE[ss], eS[ss])):.1f}; median eE {np.median(eE[ss]):.1f}")
