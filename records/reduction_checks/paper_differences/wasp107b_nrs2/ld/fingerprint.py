"""WASP-107b G395H: which reduction x limb-darkening combination matches Sing et al. 2024 on both detectors.

Light-curve sets: production, GLBS off (Stage 1 group-level background off, else production), MAST x1dints (clipped,
x1d_to_lcdata.py). Limb darkening: production fixed (MPS1), Sing's stated recipe fixed (Stagger mu_min 0 plus their q
offsets, ld_coeffs.csv sing_mu00), free q in 0-1. Our orbit, production clip, c0 + c1, least squares.
Scored against Sing: bar slope and n_sigma, median error ratio, high-pass (15-bin running median removed) correlation,
rms, and corr(Sing - fixed, this - fixed) with 'fixed' the same light curves under production LD.
usage: fingerprint.py NPROC
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl  # noqa: E402

fl.NPROC = int(sys.argv[1])
W8 = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2"
SETS = {
    "production": None,
    "glbs_off": {"nrs1": f"{W8}/red_nrs1_glbsoff/Stage4_ours_noflat_ours/*/ap4_bg8/*LCData.h5",
                 "nrs2": f"{W8}/red/Stage4_ours_noflat_ours/*/ap4_bg8/*LCData.h5"},
    "x1d": {"nrs1": f"{W8}/logs/x1d_w107_nrs1_LCData.h5", "nrs2": f"{W8}/logs/x1d_w107_nrs2_LCData.h5"},
}
ld = pd.read_csv(fl.LOGS / "ld_coeffs.csv")


def hp(y, n=15):
    return y - pd.Series(y).rolling(n, center=True, min_periods=1).median().to_numpy()


rows = []
for det in ("nrs1", "nrs2"):
    base = fl.load(det)
    keep = fl.keep_mask(len(base["t"]))
    prod = fl.production(det)
    W = prod.wave.to_numpy()
    dS, eS = fl.reference(det, prod)
    sub = ld[ld.det == det].sort_values("ch")
    u_sing = sub[["sing_mu00_u1", "sing_mu00_u2"]].to_numpy()
    for sname, pat in SETS.items():
        empty = np.zeros(len(W), bool)
        if pat is None:
            lc = base
        else:
            hits = glob.glob(pat[det])
            if len(hits) != 1:
                print(f"{det} {sname}: {len(hits)} files, skipped")
                continue
            d = xr.open_dataset(hits[0])
            f, e = d.data.values.copy(), d.err.values.copy()
            f[d.mask.values] = np.nan
            e[d.mask.values] = np.nan
            d.close()
            empty = np.isnan(f).all(axis=1)  # x1d NRS1: channels the x1dints do not cover; fitted on production, then dropped
            f[empty], e[empty] = base["flux"][empty], base["err"][empty]
            lc = dict(base, flux=f, err=e)
        fits = {
            "fixed_prod": fl.run_case(det, base["ld_quad"], fl.OURS[det], keep, lc=lc),
            "sing_recipe": fl.run_case(det, u_sing, fl.OURS[det], keep, lc=lc),
            "free_q": fl.run_case(det, base["ld_quad"], fl.OURS[det], keep, lc=lc, free_q=True),
        }
        dfix = fits["fixed_prod"].d.to_numpy()
        for lname, r in fits.items():
            dd = np.where(empty, np.nan, r.d.to_numpy())
            ee = (2 * r.rp * r.rp_err * 1e6).to_numpy()
            ok = np.isfinite(dd) & np.isfinite(ee)
            b = fl.bar(W[ok], dd[ok], ee[ok], dS[ok], eS[ok])
            c_ld = np.corrcoef((dS - dfix)[ok], (dd - dfix)[ok])[0, 1] if lname != "fixed_prod" else np.nan
            rows.append({"det": det, "lc": sname, "ld": lname, "n": int(ok.sum()), "slope_vs_sing": b["slope"],
                         "n_sigma": b["n_sigma"], "err_ratio": np.median(ee[ok] / eS[ok]),
                         "hp_corr": np.corrcoef(hp(dd[ok]), hp(dS[ok]))[0, 1],
                         "rms": np.std(dd[ok] - b["offset"] - dS[ok]), "corr_sing_minus_fixed": c_ld})
            print(rows[-1], flush=True)
out = pd.DataFrame(rows)
out.to_csv(f"{W8}/ld/fingerprint.csv.tmp", index=False)
os.replace(f"{W8}/ld/fingerprint.csv.tmp", f"{W8}/ld/fingerprint.csv")
with open(f"{W8}/ld/fingerprint.log.tmp", "w") as fh:
    fh.write(out.to_string(index=False, float_format=lambda v: f"{v:.3f}") + "\n")
os.replace(f"{W8}/ld/fingerprint.log.tmp", f"{W8}/ld/fingerprint.log")
