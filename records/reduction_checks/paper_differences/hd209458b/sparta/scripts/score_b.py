"""Score B1: our SPARTA-run errors (Xue's stated fit, logs/sparta_fits.jsonl) against Xue's SPARTA column
(spectra_v1.csv rows 43-67: 3.92-4.92 um, 0.04 um bins) and against our Eureka! errors with the same fit (item2
a_fits.jsonl label xue_free, channels centred 4.015 + 0.039 k, paired to the SPARTA bin starting 4.00 + 0.04 k).
Also: depth offset to Xue's SPARTA, scatter multiplier, and the channels passing Xue's 1.6 exclusion.
usage: score_b.py"""
import csv
import json

import numpy as np

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hd209_errors"
A = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2/logs/a_fits.jsonl"

rows = list(csv.reader(open(f"{H}/zenodo_8339133/spectra_v1.csv")))[1:]
xs = {}
xe = {}
for r in rows[41:69]:
    lo = round(float(r[5]), 2)
    xs[lo] = (float(r[7]) * 1e4, float(r[8]) * 1e4)
for r in rows:
    xe[round(float(r[0]), 2)] = (float(r[2]) * 1e4, float(r[3]) * 1e4)
ours = {}
for line in open(f"{H}/logs/sparta_fits.jsonl"):
    d = json.loads(line)
    ours[round(d["lo"], 2)] = d
a = {d["ch"]: d for d in map(json.loads, open(A)) if d["label"] == "xue_free"}

out = ["lo hi | ours_dep ours_err sm resid_rms | xueS_dep xueS_err | R_S | dDep | xueE_err | eureka_err R_E/S"]
rs, re_s, dd, sm = [], [], [], []
for lo in sorted(ours):
    d = ours[lo]
    sd, se = xs[lo]
    r = d["e_ppm"] / se
    rs.append(r)
    dd.append(d["depth_ppm"] - sd)
    sm.append(d["med"]["sm"])
    k = round((lo - 4.00) / 0.04)
    ea = a[k]["e_ppm"] if 0 <= k < 25 and abs(a[k]["wave"] - (lo + 0.02)) < 0.02 else np.nan
    if np.isfinite(ea):
        re_s.append(d["e_ppm"] / ea)
    xee = xe.get(lo, (np.nan, np.nan))[1]
    out.append(f"{lo:.2f} {d['hi']:.2f} | {d['depth_ppm']:8.1f} {d['e_ppm']:5.1f} {d['med']['sm']:.3f} {d['resid_rms_ppm']:6.0f} | "
               f"{sd:8.1f} {se:5.1f} | {r:.3f} | {d['depth_ppm'] - sd:+6.1f} | {xee:5.1f} | {ea:5.1f} {d['e_ppm'] / ea:.3f}")
rs, re_s, dd, sm = map(np.array, (rs, re_s, dd, sm))
pas = sm <= 1.6
out += ["",
        f"R_S median {np.median(rs):.3f} (range {rs.min():.3f}-{rs.max():.3f}; 16-84 {np.percentile(rs, 16):.3f}-{np.percentile(rs, 84):.3f}), n {len(rs)}",
        f"R_S, channels with sm <= 1.6: {np.median(rs[pas]) if pas.any() else np.nan:.3f}, n {pas.sum()}",
        f"R_E/S median {np.median(re_s):.3f} (range {re_s.min():.3f}-{re_s.max():.3f}), n {len(re_s)}",
        f"depth ours - Xue SPARTA: mean {dd.mean():+.1f} +- {dd.std(ddof=1) / np.sqrt(len(dd)):.1f}, median {np.median(dd):+.1f}",
        f"scatter multiplier median {np.median(sm):.3f} (range {sm.min():.3f}-{sm.max():.3f})"]
open(f"{H}/logs/score_b.log.tmp", "w").write("\n".join(out) + "\n")
import os  # noqa: E402

os.replace(f"{H}/logs/score_b.log.tmp", f"{H}/logs/score_b.log")
print("\n".join(out))
