"""LD-band test means on the SOSS published grids; WASP-166b G395M sampled step from offset_sampler.csv on current bar weights."""
import numpy as np
import pandas as pd
import mylib as M
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks"
t = pd.read_csv(f"{R}/ld_band_soss_miri/ld_band_test.csv")
print(sorted(t.grid.unique()), sorted(t.target.unique()))
for tg in ("HAT-P-12b_SOSS", "WASP-107b_SOSS", "WASP-166b_SOSS"):
    for det in sorted(t[t.target == tg].detector.unique()):
        s = t[(t.target == tg) & (t.detector == det) & (t.grid == "pub")]
        w = 1 / s.sigma_ppm**2
        print(f"{tg} {det} pub n {len(s)}: weighted mean err_a {np.sum(w*s.err_a_ppm)/np.sum(w):+.1f}, err_tp "
              f"{np.sum(w*s.err_tp_ppm)/np.sum(w):+.1f}, err_a_tp {np.sum(w*s.err_a_tp_ppm)/np.sum(w):+.1f}, "
              f"host_tp_shift {np.sum(w*s.host_tp_shift_ppm)/np.sum(w):+.1f} ppm")
v = M.load("WASP-166b", "nrs1")
o = pd.read_csv(f"{R}/baseline_w166/offset_sampler.csv")
assert np.allclose(0.5 * (o.wave_low + o.wave_hig), v["wave"], atol=1e-3)
dl, dp = o.lsq_ppm.to_numpy() / M.PPM, o.median_ppm.to_numpy() / M.PPM
print(f"WASP-166b G395M old rung 5/6 on current weights: lsq {M.bar_offset(dl, v):+.1f}, posterior median "
      f"{M.bar_offset(dp, v):+.1f}; change {M.delta(dp, dl, v)}")
print("old rung-5 lsq minus current orbit+ld_free+pos_width lsq:",
      M.delta(dl, pd.read_csv(f'{M.DIR}/rungs_perbin_WASP-166b_nrs1.csv')['orbit+ld_free+pos_width'].to_numpy() / M.PPM, v))
