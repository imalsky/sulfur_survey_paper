"""WASP-107b F444W: offsets among the three published reductions of Welbanks et al. 2024 (Zenodo 10780449: Eureka!
fiducial, Pegasus, tshirt) and of our production spectrum against each, on common bins (nearest centre within 2 nm).
Mean = inverse-variance weighted (both errors); error = bin-scatter error of the mean (std/sqrt(n))."""
import numpy as np, pandas as pd
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
R = f"{P}/records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/FinalSpectra"
S = {"eureka": f"{R}/NIRCam_F444W_Fiducial_Eureka_Spectrum.txt", "pegasus": f"{R}/Pegasus_NIRCamSpectra/NIRCam_F444W_Pegasus_Spectrum.txt",
     "tshirt": f"{R}/tshirt_NIRCamSpectra/NIRCam_F444W_tshirt_Spectrum.txt"}
sp = {k: pd.DataFrame(np.loadtxt(v), columns=["w", "bw", "d", "e"]).assign(d=lambda x: x.d * 1e6, e=lambda x: x.e * 1e6) for k, v in S.items()}
b = pd.read_csv(f"{P}/records/reduction_checks/depth_offsets/nircam/bins_WASP-107b_F444W.csv")
sp["ours_prod"] = pd.DataFrame(dict(w=b.wave, d=b.d_ours, e=b.e_ours))
def cmp(a, c):
    A, C = sp[a], sp[c]
    j = np.array([np.argmin(np.abs(C.w.values - x)) for x in A.w.values])
    ok = np.abs(C.w.values[j] - A.w.values) < 0.002
    dd = A.d.values[ok] - C.d.values[j][ok]; w = 1 / (A.e.values[ok]**2 + C.e.values[j][ok]**2)
    m = np.sum(w * dd) / np.sum(w)
    sl = np.polyfit(A.w.values[ok], dd, 1, w=np.sqrt(w))[0]
    print(f"{a:>9} - {c:<8}: n {ok.sum():2d}  mean {m:+6.1f} +- {np.std(dd, ddof=1)/np.sqrt(ok.sum()):4.1f} ppm  median {np.median(dd):+6.1f}  slope {sl:+6.1f} ppm/um")
for a, c in [("eureka", "pegasus"), ("eureka", "tshirt"), ("pegasus", "tshirt"), ("ours_prod", "eureka"), ("ours_prod", "pegasus"), ("ours_prod", "tshirt")]:
    cmp(a, c)
