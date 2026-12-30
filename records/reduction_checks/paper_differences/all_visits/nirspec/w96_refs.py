import json, numpy as np, pandas as pd
import lib as L
C, R = L.C, L.R
import least_squares_fit as LS
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
for det in ("nrs1", "nrs2"):
    s = R.load_settings("WASP-96b", det); topdir = R.topdir_of("WASP-96b")
    orb = json.loads((topdir / "orbit.json").read_text()); fits = LS.fit_channels(s, topdir, "pub", orb)
    for name in (f"G395H_{det.upper()}_R300.csv", f"G395H_{det.upper()}_R300_eureka_from_figure.csv"):
        try:
            g = C.group_bar(fits, det, P + "records/published_spectra/pass_bar_references/WASP-96b/" + name, s["fit_band_um"])
            print(f"{det} vs {name}: n{g['n_bins']} offset {g['offset_ppm']:+.1f} slope {g['slope_ppm_per_um']:+.1f} ({g['slope_over_scaled_err']:.1f}) med|r| {g['median_abs_resid_sigma']:.2f} ratio {g['median_error_ratio_ours_over_published']:.2f}")
        except Exception as ex: print(det, name, "failed", str(ex)[:200])
