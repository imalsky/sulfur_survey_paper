"""Score a set of per-bin depths with compare.group_bar (the four checks)."""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
from lib import C, R

def score(target, det, lo, hi, depth, err_depth, mult=None):
    """depth, err_depth: fractional depth (rp^2) and its error, per pub bin (full grid or in-band)."""
    s = R.load_settings(target, det)
    rp = np.sqrt(depth)
    e = err_depth / (2 * rp)
    df = pd.DataFrame(dict(rp=rp, err_lo=e, err_hi=e, scatter_mult=1.0 if mult is None else mult, wave_low=lo, wave_hig=hi))
    g = C.group_bar(df, det, s["pub_file"], s["fit_band_um"])
    return g

def line(g):
    return (f"offset {g['offset_ppm']:+.1f} ppm | slope {g['slope_ppm_per_um']:+.1f} +- {g['slope_err_scaled_ppm_per_um']:.1f} ppm/um "
            f"({g['slope_over_scaled_err']:.2f} scaled errors) | median|resid| {g['median_abs_resid_sigma']:.3f} | "
            f"frac>2sig {g['fraction_beyond_2sigma']:.3f} | error ratio {g['median_error_ratio_ours_over_published']:.3f} | "
            f"checks {[int(v) for v in g['checks'].values()]} PASS={g['pass']}")
