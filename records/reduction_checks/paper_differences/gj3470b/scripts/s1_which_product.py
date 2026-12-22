"""Which product is off at the bins where Fig. 7 and Table 3 disagree: our production depth minus the bar's offset,
against Table 3 and against the Fig. 7-implied spectrum, at bins 20 and 23 and over the block 70-89. Also the
LD-file test: sqrt(file column 1) against ExoTiC-LD Kurucz u1+u2 (q1 = (u1+u2)^2 if the file is Kipping q)."""
import sys
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F
from exotic_ld import StellarLimbDarkening
_, dp, ep = F.reference()
pr = F.production(); d, e = pr["d"].to_numpy(), pr["e"].to_numpy()
fig = np.loadtxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/fig7_unsmoothed.csv", delimiter=",", skiprows=1)[:, 2]
b = F.bar_slope(pr["wave"].to_numpy(), d, e, dp, ep)
x = pr["wave"].to_numpy() - pr["wave"].mean()
o = d - b["offset"] - np.polyval(np.polyfit(x, d - b["offset"] - dp, 1, w=1 / np.hypot(e, ep)), x) * 0  # ours minus offset
for i in (20, 23):
    print(f"bin {i}: ours-offset {o[i]:.0f} +- {e[i]:.0f}; Table 3 {dp[i]:.0f} +- {ep[i]:.0f} (diff {o[i]-dp[i]:+.0f}); Fig7-implied {fig[i]-40:.0f} (Table3 frame; diff {o[i]-fig[i]+40:+.0f})")
blk = slice(70, 90); w = 1 / np.hypot(e, ep)[blk] ** 2
for tag, ref in (("Table 3", dp), ("Fig7-implied (minus 40)", fig - 40)):
    r = (o - ref)[blk]; r0 = (o - ref)
    nb = np.r_[60:70, 90:100]
    print(f"block 70-89 vs {tag}: mean resid {np.sum(w*r)/np.sum(w):+.1f} +- {1/np.sqrt(np.sum(w)):.1f}; neighbours 60-69,90-99 mean {r0[nb].mean():+.1f}")
fil = F.their_ld_file()
E = np.loadtxt(f"{F.TOP}/nrcalong/bins_pub.txt")
for mh, logg in ((0.0, 4.78), (0.2, 4.78), (0.2, 4.695)):
    s = StellarLimbDarkening(M_H=mh, Teff=3652, logg=logg, ld_model="kurucz", ld_data_path="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/eld", verbose=0)
    u = np.array([s.compute_quadratic_ld_coeffs([lo * 1e4, hi * 1e4], "JWST_NIRCam_F322W2") for lo, hi in E])
    tot = u.sum(1)
    q2k = u[:, 0] / (2 * tot)
    print(f"M/H {mh} logg {logg}: sqrt(col1)-(u1+u2) rms {np.sqrt(np.mean((np.sqrt(fil[:,0])-tot)**2)):.4f} mean {np.mean(np.sqrt(fil[:,0])-tot):+.4f}; "
          f"col1-(u1+u2) [file as u, compare u1] rms {np.sqrt(np.mean((fil[:,0]-u[:,0])**2)):.4f}; col2-q2(kurucz) rms {np.sqrt(np.mean((fil[:,1]-q2k)**2)):.4f}; col2-u2 rms {np.sqrt(np.mean((fil[:,1]-u[:,1])**2)):.4f}")
