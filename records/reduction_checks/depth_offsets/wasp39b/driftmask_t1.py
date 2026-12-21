"""T1 on Carter's G395H record light curves with the record's driftmask applied (masked integrations dropped)."""
import sys, h5py, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L
Z = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/carter/ZENODO"
P, A, B, T0 = 4.0552842518, 11.3904973685, 0.4497905049, 2459791.6120684328 - 2400000.5
o = dict(t0=T0, per=P, a=A, inc=L.inc_from_b(A, B))
for mode in ("NIRSpec_G395H_NRS1", "NIRSpec_G395H_NRS2"):
    h = h5py.File(f"{Z}/3_SPECTROSCOPIC_LIGHT_CURVES/{mode}/R100/S4_wasp39b_ap0_bg0_LCData.h5")
    t = h["time"][()].astype(float); f = h["data"][()].astype(float); e = h["err"][()].astype(float)
    m = h["mask"][()].astype(bool); ld = h["exotic-ld_quad"][()].astype(float)
    dm = h["driftmask"][()].astype(bool) if "driftmask" in h else None
    tab = pd.read_csv(f"{Z}/4_TRANSMISSION_SPECTRA/Fixed_LimbDarkening/{mode}/R100.csv")
    d_tab = tab["rp/rs"].to_numpy() ** 2
    print(mode, "driftmask", None if dm is None else (dm.shape, int(dm.sum()), np.flatnonzero(dm)[:20]))
    for lab, mm in (("mask", m), ("mask|driftmask", m | dm[None, :] if dm is not None and dm.ndim == 1 else m | dm if dm is not None else m),
                    ("mask|NOT driftmask", m | np.logical_not(dm)[None, :] if dm is not None and dm.ndim == 1 else m)):
        d = L.fit_all(t, f, e, mm, o, ld)[0]
        print(f"  {lab:20s} T1 minus table: mean {np.mean(d - d_tab)*1e6:+.1f} ppm, rms {np.std(d - d_tab)*1e6:.1f}")
