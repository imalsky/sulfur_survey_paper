"""Visits of the row-by-row 1/f test and their settings (paths, unlit columns, injection band)."""
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
R = f"{P}/scratch/overnight/rowtest"
FROZEN = f"{R}/frozen"
PY = "/home/imalsky/VULCAN_Project/.eureka-env/bin/python"

# unlit: columns [c0, c1) used for the row median of form (b) (Zhang et al. 2025 Sec. 2: 1894-2044 for F322W2,
# 4-600 for F444W); rowa: Eureka!'s bg_x1, bg_x2 (fitbg uses columns < bg_x1 and > bg_x2, so only unlit columns
# and the 4 reference columns at that edge enter); band: the 200 ppm injected band (um).
VISITS = {
    "HD189733b_F444W": dict(prog="1633", obs=5, filt="F444W", unlit=(4, 600), rowa=(600, 2047), band=(4.40, 4.50)),
    "HD209458b_F444W": dict(prog="1274", obs=3, filt="F444W", unlit=(4, 600), rowa=(600, 2047), band=(4.40, 4.50)),
    "HD189733b_F322W2": dict(prog="1633", obs=4, filt="F322W2", unlit=(1894, 2044), rowa=(0, 1893), band=(3.40, 3.50)),
    "GJ3470b_F322W2": dict(prog="1185", obs=16, filt="F322W2", unlit=(1894, 2044), rowa=(0, 1893), band=(3.40, 3.50)),
    "WASP-107b_F444W": dict(prog="1185", obs=9, filt="F444W", unlit=(4, 600), rowa=(600, 2047), band=(4.40, 4.50)),
}
INJ_BASE_PPM = 1000.0
INJ_SLOPE_PPM_UM = 200.0
INJ_BAND_PPM = 200.0


def inj_depth_ppm(wave_um, target):
    """Injected depth (ppm) at wavelength wave_um: base + slope about the band centre of the filter + one band."""
    v = VISITS[target]
    wc = 4.45 if v["filt"] == "F444W" else 3.2
    lo, hi = v["band"]
    import numpy as np
    w = np.asarray(wave_um, float)
    return INJ_BASE_PPM + INJ_SLOPE_PPM_UM * (w - wc) + INJ_BAND_PPM * ((w >= lo) & (w < hi))
