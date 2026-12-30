"""Is Table 3 itself smoothed? Lag-1 and lag-2 correlation of first differences (white noise: -0.5, 0; a 3-point
boxcar: 0 and -1/3 ... computed here by simulation), for Table 3, Table 4 and our production spectrum."""
import sys
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F
RAW = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/beatty24_GJ3470b"
def ac(v):
    dv = np.diff(v)
    dv = dv - dv.mean()
    return [np.sum(dv[:-k] * dv[k:]) / np.sum(dv * dv) for k in (1, 2, 3)]
t3 = np.loadtxt(f"{RAW}/apjlad55e9t3_mrt.txt", skiprows=20)[:, 2]
t4 = np.loadtxt(f"{RAW}/apjlad55e9t4_mrt.txt", skiprows=17)[:, 2]
ours = F.production()["d"].to_numpy()
for tag, v in (("Table 3", t3), ("Table 4", t4), ("ours", ours)):
    print(f"{tag:8s} n {len(v)} diff autocorr lag1-3 {np.round(ac(v), 3)}")
rng = np.random.default_rng(1)
for n in (1, 3, 7):
    s = np.array([ac(np.convolve(rng.normal(size=100 + n - 1), np.ones(n) / n, "valid")) for _ in range(4000)])
    print(f"sim box{n}: mean {s.mean(0).round(3)} sd {s.std(0).round(3)}")
