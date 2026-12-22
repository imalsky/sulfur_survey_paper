"""Share of each science bin's columns lost to the static-flag rule, split into flagged columns and neighbours."""
import glob, json, os
import h5py, numpy as np, pandas as pd
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows/"
out = []
for b in sorted(glob.glob(P + "*/*/bins_sci.txt")):
    t, det = b.split("/")[-3:-1]
    if t.endswith("_inj"):
        continue
    runs = sorted((r for r in glob.glob(f"{P}{t}/{det}/Stage3/S3_*") if glob.glob(r + "/ap*/*SpecData.h5")), key=os.path.getmtime)
    if not runs:
        print("no Stage 3:", t, det)
        continue
    m = json.load(open(runs[-1] + "/STAGE3_COMPLETE")).get("masked_columns")
    if not m:
        continue
    d = h5py.File(glob.glob(runs[-1] + "/ap*/*SpecData.h5")[0], "r")
    x, w = d["x"][:], d["wave_1d"][:]
    core = {c for c in m if (c - 1 in m or c - 1 < x.min()) and (c + 1 in m or c + 1 > x.max())}
    for lo, hi in np.loadtxt(b, ndmin=2):
        i = (w >= lo) & (w < hi)
        out.append((t, det, (lo + hi) / 2, i.sum(), np.isin(x[i], m).sum(), np.isin(x[i], list(core)).sum()))
D = pd.DataFrame(out, columns="target det wave ncol masked flagged".split())
D["frac"] = D.masked / D.ncol
D.to_csv(W + "frac.csv", index=False)
print(D.groupby(["target", "det"]).agg(med=("frac", "median"), mx=("frac", "max"), n=("frac", "size"), ncol=("ncol", "median")).round(2).to_string())
print(D.sort_values("frac", ascending=False).head(25).to_string())
