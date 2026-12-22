"""Score B4: SPARTA 5ab16f9 extract_transit_limited.py (emcee) errors on the 25 bins against Xue's SPARTA column and
our dynesty fit (logs/sparta_fits.jsonl); error factor against sm. usage: score_b4.py"""
import csv
import glob
import json
import os

import numpy as np

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hd209_errors"
rows = list(csv.reader(open(f"{H}/zenodo_8339133/spectra_v1.csv")))[1:]
xs = {round(float(r[5]), 2): (float(r[7]) * 1e4, float(r[8]) * 1e4) for r in rows[41:69]}
dy = {round(d["lo"], 2): d for d in map(json.loads, open(f"{H}/logs/sparta_fits.jsonl"))}
out = ["lo | emcee_dep emcee_err(lo,hi) efac | dyn_dep dyn_err sm | xueS_err | R_emcee emcee/dyn efac/sm | dep_emcee-dyn"]
R, Q, F, D = [], [], [], []
for d in sorted(glob.glob(f"{H}/b4/bin_*")):
    lo = int(d.rsplit("_", 1)[1]) / 1000
    r = np.loadtxt(f"{d}/result.txt", ndmin=2)[-1]
    ch = np.load(glob.glob(f"{d}/chain_*.npy")[0])
    dep, elo, ehi = r[2] * 1e6, r[3] * 1e6, r[4] * 1e6
    e = 0.5 * (elo + ehi)
    ef = np.median(ch[:, 1])
    k = round(lo, 2)
    y = dy[k]
    R.append(e / xs[k][1]); Q.append(e / y["e_ppm"]); F.append(ef / y["med"]["sm"]); D.append(dep - y["depth_ppm"])
    out.append(f"{lo:.2f} | {dep:8.1f} {e:5.1f} ({elo:4.1f},{ehi:4.1f}) {ef:.3f} | {y['depth_ppm']:8.1f} {y['e_ppm']:5.1f} {y['med']['sm']:.3f} | "
               f"{xs[k][1]:5.1f} | {R[-1]:.3f} {Q[-1]:.3f} {F[-1]:.3f} | {D[-1]:+6.1f}")
R, Q, F, D = map(np.array, (R, Q, F, D))
out += ["", f"n {len(R)}",
        f"R_emcee median {np.median(R):.3f} (16-84 {np.percentile(R, 16):.3f}-{np.percentile(R, 84):.3f})",
        f"emcee/dynesty error median {np.median(Q):.3f} (16-84 {np.percentile(Q, 16):.3f}-{np.percentile(Q, 84):.3f}, range {Q.min():.3f}-{Q.max():.3f})",
        f"error factor / sm median {np.median(F):.3f} (range {F.min():.3f}-{F.max():.3f})",
        f"depth emcee - dynesty: mean {D.mean():+.1f} +- {D.std(ddof=1) / np.sqrt(len(D)):.1f}, slope {np.polyfit(np.arange(len(D)) * 0.04, D, 1)[0]:+.1f} ppm/um"]
open(f"{H}/logs/score_b4.log.tmp", "w").write("\n".join(out) + "\n")
os.replace(f"{H}/logs/score_b4.log.tmp", f"{H}/logs/score_b4.log")
print("\n".join(out))
