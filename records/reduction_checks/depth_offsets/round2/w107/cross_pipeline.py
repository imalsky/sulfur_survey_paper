"""WASP-107b NIRCam: ours (production, pass-bar bins) against Welbanks et al. 2024's three reductions (Eureka!
fiducial = pass-bar reference, tshirt, Pegasus; Zenodo 10780449 FinalSpectra), and their reductions against each
other. Matching by bin centre within 1 nm. Weighted mean of A - B with the quadrature error, error scaled by scatter."""
import numpy as np, pandas as pd
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
F = f"{P}/records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/FinalSpectra"
def wm(d, e):
    w = 1 / e**2; m = np.sum(w * d) / np.sum(w)
    return m, np.sqrt(np.sum(w * (d - m) ** 2) / (len(d) - 1) / np.sum(w)), len(d)
for f in ("F444W", "F322W2"):
    b = pd.read_csv(f"{P}/scratch/depth_offsets/nircam/bins_WASP-107b_{f}.csv")
    S = {"Eureka": np.loadtxt(f"{F}/NIRCam_{f}_Fiducial_Eureka_Spectrum.txt"),
         "tshirt": np.loadtxt(f"{F}/tshirt_NIRCamSpectra/NIRCam_{f}_tshirt_Spectrum.txt"),
         "Pegasus": np.loadtxt(f"{F}/Pegasus_NIRCamSpectra/NIRCam_{f}_Pegasus_Spectrum.txt")}
    S["ours"] = np.column_stack([b.wave, 0 * b.wave, b.d_ours / 1e6, b.e_ours / 1e6])
    print(f"== WASP-107b {f}: ours {len(b)} bins")
    def pair(a, c, tol=0.0016):
        A, C = S[a], S[c]
        i = [int(np.argmin(np.abs(C[:, 0] - x))) for x in A[:, 0]]
        ok = np.abs(C[i, 0] - A[:, 0]) < tol
        d = (A[ok, 2] - C[np.array(i)[ok], 2]) * 1e6
        e = np.hypot(A[ok, 3], C[np.array(i)[ok], 3]) * 1e6
        return wm(d, e)
    for a, c in [("ours", "Eureka"), ("ours", "tshirt"), ("ours", "Pegasus"), ("tshirt", "Eureka"), ("Pegasus", "Eureka"), ("Pegasus", "tshirt")]:
        m, me, n = pair(a, c)
        print(f"  {a:8s} - {c:8s} {m:+7.1f} +- {me:4.1f}  ({n} bins)")
