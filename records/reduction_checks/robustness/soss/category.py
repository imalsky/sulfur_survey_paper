"""Worst S (max of S and F) and worst |E| per category of choice, per visit and order -> category_matrix.csv"""
import pandas as pd

import rb

pd.set_option("display.width", 250)
M = pd.read_csv(f"{rb.OUT}/metrics.csv")
CAT = {"ld_grid": ["ld_stagger", "ld_kurucz", "ld_mps2"], "ld_free": ["ld_prior0.1", "ld_prior0.2", "ld_free"],
       "orbit_lit": ["orbit_lit"], "orbit_paper": ["orbit_paper"], "orbit_joint": ["orbit_joint"], "orbit_pm1sig": ["orbit_bm", "orbit_bp"],
       "base_const": ["base_const"], "base_quad": ["base_quad"], "trim": ["trim_none", "trim_p30m"], "trim_60m": ["trim_p60m"],
       "reject": ["clip3", "clip4", "clip5", "no_s4_clip"], "events": [a for a in M.alt.unique() if a.startswith("event_") and not a.startswith("event_step_best") and a != "event_step200"],
       "w96b_step": ["event_step_best", "event_step_best_clip3", "event_step200"],
       "mask": ["mask_none", "mask_wide2"]}
rows = []
for (t, o), g in M.groupby(["target", "order"]):
    r = dict(visit=t.replace("_SOSS", ""), order=o)
    pre = "win_" if o == "order1" else ""
    g = g.assign(S=g[pre + "S"], F=g[pre + "F"], E=g[pre + "E"])
    for c, alts in CAT.items():
        x = g[g.alt.isin(alts)]
        if x.empty:
            continue
        i = x.S.idxmax()
        r[f"{c}_S"] = round(x.S.max(), 2)
        r[f"{c}_F"] = round(x.F.max(), 2)
        r[f"{c}_E"] = round(x.E.abs().max(), 2)
        r[f"{c}_alt"] = x.loc[i, "alt"]
    rows.append(r)
C = pd.DataFrame(rows)
C.to_csv(f"{rb.OUT}/category_matrix.csv", index=False)
for k in ("S", "F", "E"):
    cols = ["visit", "order"] + [c for c in C.columns if c.endswith(f"_{k}")]
    print(f"--- max {k} per category")
    print(C[cols].rename(columns=lambda c: c.replace(f"_{k}", "")).to_string(index=False))
