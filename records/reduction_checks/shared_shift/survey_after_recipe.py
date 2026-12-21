"""After-recipe residuals (our depth minus published, after the published recipe is applied to our light curves), by mode,
transcribed from scratch/depth_offsets/all_visits.csv and round2/summary_round2.csv (first number where a row gives two;
WASP-15b with the cosmic-ray cut; HAT-P-1b NRS1 after Ashtari's orbit). usage: survey_after_recipe.py"""
import numpy as np
R = {
 "NIRCam": [("WASP-39b F322W2", -1.7, 7.1), ("WASP-80b F322W2", 12.6, 4.5), ("WASP-80b F444W", 2.4, 10.7),
            ("HD189733b F322W2", 22.5, 5.7), ("HD189733b F444W", -7.2, 3.8), ("GJ3470b F322W2", -24.6, 4.4),
            ("GJ3470b F444W", -6.4, 6.6), ("WASP-107b F322W2", -2.3, 5.4), ("WASP-107b F444W (linear recipe; quadratic -26.4)", 44.7, 6.0),
            ("HD209458b F322W2", -0.8, 2.4), ("HD209458b F444W (Xue recipe, low end)", -17.0, 2.5)],
 "SOSS": [("WASP-39b o1", -17.1, 4.3), ("WASP-39b o2", -17.3, 9.2), ("HAT-P-12b o1", 2.9, 3.7),
          ("WASP-166b o1", -3.7, 2.0), ("WASP-107b o1", 35.0, 3.7)],
 "NIRSpec": [("WASP-39b nrs1", 1.1, 8.0), ("WASP-39b nrs2", 7.9, 5.9), ("WASP-15b nrs1", -0.1, 6.7),
             ("WASP-15b nrs2", 15.3, 8.4), ("HAT-P-30b nrs1", 6.6, 2.7), ("HAT-P-30b nrs2", 2.3, 2.9),
             ("NGTS-2b nrs1", -0.3, 2.9), ("NGTS-2b nrs2", -9.0, 6.6), ("HAT-P-1b nrs1", 3.4, 4.0),
             ("HAT-P-12b nrs1 (no recipe)", 16.2, 9.2)],
}
for mode, rows in R.items():
    v = np.array([r[1] for r in rows]); e = np.array([r[2] for r in rows]); w = 1 / e**2
    m = np.sum(w * v) / w.sum()
    chi = np.sum(w * (v - m) ** 2) / (len(v) - 1)
    print(f"{mode}: n {len(v)}, weighted mean {m:+.1f} +- {np.sqrt(chi/w.sum()):.1f} (scatter-scaled), median {np.median(v):+.1f}, "
          f"rms {np.std(v):.1f}, negative {np.sum(v<0)} / positive {np.sum(v>0)}, reduced chi2 about the mean {chi:.1f}")
