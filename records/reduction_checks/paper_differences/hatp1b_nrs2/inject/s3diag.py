"""Where the injection's excess appears: per column, (injected / control spectrum - 1) against the injected (f - 1),
for optimal and box spectra, and the change of the Stage 3 sky level (per pixel) in the injected integrations."""
import json, sys
import batman, h5py
import numpy as np
H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2"
for tag, tree in (("lin12", "hp1_injlin12"), ("lin12all", "hp1_injall")):
    meta = json.load(open(f"{H}/inject/inject_{tag}.json" if tag == "lin12" else f"{H}/inject/uncal_lin12all/inject.json"))
    fi = h5py.File(f"{H}/{tree}/Stage3_ours_noflat/S3_2026-12-22_hatp1b_nrs2_run1/ap4_bg8/S3_hatp1b_nrs2_ap4_bg8_SpecData.h5", "r")
    fc = h5py.File(f"{H}/hp1_ctrl/Stage3_ours_noflat/S3_2026-12-22_hatp1b_nrs2_run1/ap4_bg8/S3_hatp1b_nrs2_ap4_bg8_SpecData.h5", "r")
    t = fi["time"][:].astype(np.float64)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = meta["t0_mjd"], meta["per"], meta["rp_inj"], meta["a"], 90.0, 0.0, 90.0
    p.limb_dark, p.u = "uniform", []
    f = batman.TransitModel(p, t).light_curve(p)
    full = f <= f.min() + 1e-9
    w = fi["wave_1d"][:]
    out = [tag]
    for key in ("optspec", "stdspec"):
        a, c = fi[key][:].astype(float), fc[key][:].astype(float)
        r = np.nanmedian(a[full] / c[full], axis=0)  # per column, in full transit
        eps = (r - 1) / (f.min() - 1) - 1  # fractional recovery error per column
        bands = [(3.8, 4.2), (4.2, 4.65), (4.65, 4.9), (4.9, 5.2)]
        out.append(f"  {key}: recovery error by band " + "  ".join(f"{lo}-{hi}: {np.nanmedian(eps[(w >= lo) & (w < hi)]):+.4f}" for lo, hi in bands))
    sk_i, sk_c = fi["skylev"][:].astype(float), fc["skylev"][:].astype(float)
    dsk = np.nanmedian(sk_i[full] - sk_c[full], axis=0)
    out.append(f"  skylev (per pixel) control median {np.nanmedian(sk_c):+.3f}; change in full transit, median over columns {np.nanmedian(dsk):+.4f}; by band "
               + "  ".join(f"{np.nanmedian(dsk[(w >= lo) & (w < hi)]):+.4f}" for lo, hi in bands))
    sp = np.nanmedian(fc["optspec"][:][full], axis=0)
    out.append(f"  aperture flux per column (control, median) by band " + "  ".join(f"{np.nanmedian(sp[(w >= lo) & (w < hi)]):.1f}" for lo, hi in bands))
    print("\n".join(out))
