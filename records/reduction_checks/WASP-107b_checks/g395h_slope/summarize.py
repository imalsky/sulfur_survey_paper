"""Collect the bar statistics of every case (s3, s5) per detector, with the chi-square change of our light curves
against the base refit divided by the median production scatter_mult squared (Stage 4 errors underestimate the
scatter), so it reads as a likelihood difference.

usage: summarize.py   (writes logs/summary.csv, logs/summary.log)
"""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

s3 = pd.read_csv(fl.LOGS / "s3_cases.csv")
s5 = pd.read_csv(fl.LOGS / "s5_pooled.csv")
mu = s5.mu_min.map(lambda m: f"{m:.1f}")
s5["case"] = "overall offset mu" + mu + ": " + s5.case.str.replace("overall offset", "")
s5 = s5.rename(columns={"chi2": "chi2_sum"})
allc = pd.concat([s3, s5], ignore_index=True)
rows = []
for det in ("nrs1", "nrs2"):
    sm2 = fl.production(det).scatter_mult.median() ** 2
    sub = allc[allc.det == det].copy()
    base = sub.loc[sub.case == "base", "chi2_sum"].iloc[0]
    sub["dchi2_scaled"] = (sub.chi2_sum - base) / sm2
    rows.append(sub)
out = pd.concat(rows, ignore_index=True)
cols = ["case", "det", "slope", "n_sigma", "offset", "med_abs", "frac2", "ratio", "dchi2_scaled"]
out[cols].to_csv(fl.LOGS / "summary.csv", index=False)
wide = out.pivot(index="case", columns="det", values=["slope", "n_sigma", "med_abs", "dchi2_scaled"])
order = list(dict.fromkeys(out.case))
with open(fl.LOGS / "summary.log", "w") as f:
    text = wide.loc[order].round(2).to_string()
    print(text)
    print("dchi2_scaled: not comparable across cases that change the clipped integrations (spot, trim)", file=f)
    print(text, file=f)
