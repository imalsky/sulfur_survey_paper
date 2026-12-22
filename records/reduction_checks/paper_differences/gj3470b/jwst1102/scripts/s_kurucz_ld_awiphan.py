"""What is Beatty et al.'s LD file (LDCoeffs_ATLAS_F322W2_nl100.txt): Kipping q or quadratic u? Compute ExoTiC-LD
Kurucz (ATLAS9) quadratic u for GJ 3470 per published bin and compare with the file read as u and read as q.
Stellar numbers: Kosiarek et al. 2019 Teff 3652 K (records/planet_parameters/ars/ars_ps_rows.csv:4); log g and
[M/H] are run at several values because only Teff is on disk."""
import sys
import numpy as np
from exotic_ld import StellarLimbDarkening
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F
E = np.loadtxt(f"{F.TOP}/nrcalong/bins_pub.txt")
fil = F.their_ld_file()
asq = F.q_to_u(fil)
for mh, teff, logg in ((0.2, 3600, 4.695), (0.2, 3600, 4.78), (0.0, 3600, 4.695), (0.2, 3652, 4.78)):
    try:
        s = StellarLimbDarkening(M_H=mh, Teff=teff, logg=logg, ld_model="kurucz", ld_data_path="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/eld", verbose=0)
    except Exception as ex:
        print(mh, teff, logg, "failed", ex); continue
    u = np.array([s.compute_quadratic_ld_coeffs([lo * 1e4, hi * 1e4], "JWST_NIRCam_F322W2") for lo, hi in E])
    for tag, ref in (("file as u", fil), ("file as q->u", asq)):
        d = u - ref
        print(f"M/H {mh} Teff {teff} logg {logg}: kurucz u1 {u[0,0]:.3f}..{u[-1,0]:.3f} u2 {u[0,1]:.3f}..{u[-1,1]:.3f} | {tag}: "
              f"u1 {ref[0,0]:.3f}..{ref[-1,0]:.3f} u2 {ref[0,1]:.3f}..{ref[-1,1]:.3f}; rms du1 {np.sqrt(np.mean(d[:,0]**2)):.4f} du2 {np.sqrt(np.mean(d[:,1]**2)):.4f}")
