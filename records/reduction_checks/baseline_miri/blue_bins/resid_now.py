"""Per-bin residuals of the current WASP-39b MIRI product against the pinned Powell Eureka! reference."""

import glob, numpy as np, pandas as pd
from pathlib import Path

P = str(Path(__file__).resolve().parents[4]) + "/"
T = P + "data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/"
rows = []
for f in glob.glob(T + "Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
    t = pd.read_csv(f).set_index("Parameter")
    ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
    r = dict(
        ch=ch,
        rp=t.loc["rp", "50th"],
        elo=t.loc["rp", "50th"] - t.loc["rp", "16th"],
        ehi=t.loc["rp", "84th"] - t.loc["rp", "50th"],
    )
    for p in ("r0", "r1", "c0", "c1", "u1", "u2", "scatter_mult"):
        if p in t.index:
            r[p] = t.loc[p, "50th"]
    rows.append(r)
o = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
pub = pd.read_csv(P + "records/published_spectra/pass_bar_references/WASP-39b/MIRI_LRS_Eureka_pinned.csv").iloc[:20]
d_o = o.rp**2
e_o = o.rp * (o.elo + o.ehi)
d_p = pub["rp/rs"] ** 2
e_p = pub["rp/rs"] * (pub["rp/rs_err_low"] + pub["rp/rs_err_hih"])
s = np.hypot(e_o, e_p)
w = 1 / s**2
off = np.sum(w * (d_o - d_p)) / np.sum(w)
print("offset ppm", off * 1e6)
o["wave"] = pub.wave
o["d_ours"] = d_o * 1e6
o["d_pub"] = d_p * 1e6
o["e_o"] = e_o * 1e6
o["e_p"] = e_p * 1e6
o["diff"] = (d_o - d_p) * 1e6
o["resid_sig"] = (d_o - off - d_p) / s
o["diff_over_epub"] = (d_o - off - d_p) / e_p
pd.set_option("display.width", 250)
print(o.drop(columns=["rp", "elo", "ehi"]).round(4).to_string())
