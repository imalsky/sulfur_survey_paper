"""Split ours - published per bin into reduction (ours vs record LCs, same fit) and fit (record LCs, our fit vs
published) parts, and size limb darkening (ours vs the record's table; free) and the ramp (bounds; trimmed start).
"""

import numpy as np
import pandas as pd

import lcfit as L

t, d, e, k, ld_o, extra = L.ours()
tr, dr, er, kr, mod = L.record()
ld_r = L.record_ld()
pub = pd.read_csv(L.P + "records/published_spectra/pass_bar_references/WASP-39b/MIRI_LRS_Eureka_pinned.csv").iloc[:20]
dpub = pub["rp/rs"].to_numpy() ** 2 * 1e6
epub = (pub["rp/rs"] * (pub["rp/rs_err_low"] + pub["rp/rs_err_hih"])).to_numpy() * 1e6
mc = pd.read_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/mcmc_now.csv") if False else None

Fo, Fr = L.Fitter(t), L.Fitter(tr)
rows = []
for i in range(20):
    a = Fo.fit(d[i], e[i], k[i], ld_o[i])  # ours, driver model
    b = Fr.fit(dr[i], er[i], kr[i], ld_o[i])  # record LCs, driver model
    c = Fr.fit(dr[i], er[i], kr[i], ld_r[i])  # record LCs, record LD table fixed
    f = Fr.fit(dr[i], er[i], kr[i], ld_r[i], ld_free=True)  # record LCs, record LD free N(table, 0.1)
    g = Fo.fit(d[i], e[i], k[i], ld_r[i])  # ours, record LD fixed
    h = Fo.fit(d[i], e[i], k[i], ld_r[i], ld_free=True)  # ours, record LD free
    rows.append(
        dict(
            ch=i,
            wave=pub.wave[i],
            u1_o=ld_o[i, 0],
            u2_o=ld_o[i, 1],
            u1_r=ld_r[i, 0],
            u2_r=ld_r[i, 1],
            pub=dpub[i],
            epub=epub[i],
            ours=a["depth"],
            e_ours=a["edepth"],
            rec=b["depth"],
            rec_ldr=c["depth"],
            rec_ldfree=f["depth"],
            ours_ldr=g["depth"],
            ours_ldfree=h["depth"],
            r1_o=a["r1"],
            r1_r=b["r1"],
            r0_o=a["r0"],
            r0_r=b["r0"],
            n_o=a["n"],
            n_r=b["n"],
        )
    )
    print(i, flush=True)
o = pd.DataFrame(rows)
o["red"] = o.ours - o.rec
o["fit"] = o.rec - o.pub
o["ld_part"] = o.rec - o.rec_ldr
o.to_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/exp1_split.csv", index=False)
pd.set_option("display.width", 250)
cols = [
    "wave",
    "u1_o",
    "u2_o",
    "u1_r",
    "u2_r",
    "pub",
    "epub",
    "ours",
    "rec",
    "red",
    "fit",
    "rec_ldr",
    "rec_ldfree",
    "ours_ldr",
    "ours_ldfree",
    "r1_o",
    "r1_r",
    "n_o",
    "n_r",
]
print(o[cols].round(3).to_string())
