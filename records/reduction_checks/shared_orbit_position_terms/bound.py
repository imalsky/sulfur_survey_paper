"""Largest shift any retrieved parameter could take, in its own standard deviations, from each change of recipe.

For a model linear in its parameters with independent bin errors, a change v of the data moves any parameter by at most
sqrt(sum((v / sigma)^2)) of its standard deviation; a free offset per group removes the group's weighted mean of v first.
Also: distance from the published spectra before and after, and the consistency of the detectors summed over the visits.
"""
import json
import os

import numpy as np
import pandas as pd

D = os.path.dirname(os.path.abspath(__file__))
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
G = {
    "WASP-96b": [("WASP-96b_SOSS", "order1"), ("WASP-96b", "nrs1"), ("WASP-96b", "nrs2")],
    "WASP-166b": [("WASP-166b_SOSS", "order1"), ("WASP-166b", "nrs1")],
    "TOI-1130b": [("TOI-1130b_SOSS", "order1"), ("TOI-1130b", "nrs1"), ("TOI-1130b", "nrs2")],
    "HD189733b": [("HD189733b_F322W2", "nrcalong"), ("HD189733b_F444W", "nrcalong")],
    "HAT-P-26b": [("HAT-P-26b", "nrs1"), ("HAT-P-26b", "nrs2")],
    "WASP-15b": [("WASP-15b", "nrs1"), ("WASP-15b", "nrs2")],
    "GJ3470b": [("GJ3470b_F322W2", "nrcalong"), ("GJ3470b_F444W", "nrcalong")],
    "HAT-P-30b": [("HAT-P-30b", "nrs1"), ("HAT-P-30b", "nrs2")],
    "HAT-P-1b": [("HAT-P-1b", "nrs1"), ("HAT-P-1b", "nrs2")],
    "NGTS-2b": [("NGTS-2b", "nrs1"), ("NGTS-2b", "nrs2")],
    "WASP-80b": [("WASP-80b_F322W2", "nrcalong"), ("WASP-80b_F444W", "nrcalong")],
    "WASP-39b": [("WASP-39b_SOSS", "order1"), ("WASP-39b_F322W2", "nrcalong"), ("WASP-39b", "nrs1"), ("WASP-39b", "nrs2")],
    "HAT-P-12b": [("HAT-P-12b_SOSS", "order1"), ("HAT-P-12b", "nrs1")],
    "WASP-107b": [("WASP-107b_SOSS", "order1"), ("WASP-107b_F322W2", "nrcalong"), ("WASP-107b_F444W", "nrcalong"), ("WASP-107b_G395H", "nrs1"), ("WASP-107b_G395H", "nrs2")],
}
rows = []
for p, groups in G.items():
    z = np.load(f"{D}/out/{p}.npz")
    r = dict(planet=p)
    for tag in ("visit", "all", "pos", "pos2"):
        tot = 0.0
        for v, d in groups:
            k = lambda n: z[f"{v}|{d}|{n}"]  # noqa: B023, E731
            if f"{v}|{d}|{tag}" not in z.files:
                continue
            q = (k("wl_lo") > 1.017) & np.isfinite(k(tag) - k("base"))
            c, w = (k(tag) - k("base"))[q], 1 / k("perr")[q] ** 2
            tot += (w * (c - (w * c).sum() / w.sum()) ** 2).sum()
        r[tag] = np.sqrt(tot)
    rows.append(r)
t = pd.DataFrame(rows)
t.to_csv(f"{D}/out/bound.csv", index=False)
print("upper bound on any parameter's shift, in sigma (overlap cuts between modes ignored)\n", t.round(3).to_string())
o = pd.read_csv(f"{D}/out/table_orbit.csv")
s = []
for v in o[o.det == "nrs2"].visit:
    if v == "WASP-107b_G395H":
        continue
    a, b = (o[(o.visit == v) & (o.det == d)].iloc[0] for d in ("nrs1", "nrs2"))
    s.append(dict(visit=v, step_now=b.off_pub - a.off_pub, step_visit=b.off_pub + b.visit_mean - a.off_pub - a.visit_mean, step_all=b.off_pub + b.all_mean - a.off_pub - a.all_mean,
                  off1_now=a.off_pub, off2_now=b.off_pub, off1_visit=a.off_pub + a.visit_mean, off2_visit=b.off_pub + b.visit_mean))
s = pd.DataFrame(s)
print(s.round(1).to_string())
print("rms NRS2-NRS1 step of ours minus published:", {c: round(float(np.sqrt((s[c] ** 2).mean())), 1) for c in ("step_now", "step_visit", "step_all")})
sh = s[s.visit.isin(["HAT-P-1b", "WASP-96b", "HAT-P-26b", "WASP-39b", "NGTS-2b"])]
print("  the five whose compared spectrum uses one orbit:", {c: round(float(np.sqrt((sh[c] ** 2).mean())), 1) for c in ("step_now", "step_visit", "step_all")})
f = pd.concat([pd.read_csv(f"{D}/out/{p}_consistency.csv") for p in list(G) + ["HD209458b"]])
from scipy.stats import chi2

f["p"], f["p_beta"] = chi2.sf(f.rise, f.dof), chi2.sf(f.rise_beta, f.dof)
print(f.round(4).to_string())
nir = [v for v in o[o.det == "nrs2"].visit]
for lab, q in (("two NIRSpec detectors, fixed LD", f[f.tag.isin(nir)]), ("two NIRSpec detectors, free LD", f[f.tag.isin([v + " free LD" for v in nir])]),
               ("  same without HAT-P-1b, fixed LD", f[f.tag.isin([v for v in nir if v != "HAT-P-1b"])])):
    print(lab, f"sum of rises {q.rise.sum():.1f} (beta {q.rise_beta.sum():.1f}) for {q.dof.sum()}; p {chi2.sf(q.rise.sum(), q.dof.sum()):.2g} (beta {chi2.sf(q.rise_beta.sum(), q.dof.sum()):.2g})")
l = pd.read_csv(f"{D}/out/table_ldtransfer.csv")
two = l[l.visit.isin(nir)]
for t_ in ("own", "visit", "all"):
    w = two.pivot(index="visit", columns="det", values=t_ + "_mean")
    print("limb-darkening transfer, NIRSpec:", t_, "rms mean bias", round(float(np.sqrt((two[t_ + "_mean"] ** 2).mean())), 1), "rms NRS2-NRS1 step", round(float(np.sqrt(((w.nrs2 - w.nrs1) ** 2).mean())), 2), "rms slope", round(float(np.sqrt((two[t_ + "_slope"] ** 2).mean())), 2))
