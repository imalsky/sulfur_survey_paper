"""Table of each variant's white-light fit: r0, r1, rp, depth, a, inc, t0, c1, residual screen."""

import glob
import json
import os
import sys
import pandas as pd

W = sys.argv[1]
base = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_MIRI_LRS"
runs = {"failed (trim 23, r1 5-100)": base}
runs.update({v: f"{W}/{v}/data/inhouse_reductions/WASP-107b_MIRI_LRS" for v in ("A", "B1", "B2", "C")})
for name, top in runs.items():
    csv = glob.glob(top + "/mirimage/Stage5_white_ramp/S5_*/*/S5_emcee_fitparams_white.csv")[0]
    t = pd.read_csv(csv).set_index("Parameter")
    m = lambda k: (t.loc[k, "50th"], t.loc[k, "50th"] - t.loc[k, "16th"], t.loc[k, "84th"] - t.loc[k, "50th"])
    rp = m("rp")
    line = (
        f"{name:28s} r0 {m('r0')[0] * 1e6:7.0f} ppm  r1 {m('r1')[0]:7.2f} -{m('r1')[1]:.2f} +{m('r1')[2]:.2f}  "
        f"rp {rp[0]:.5f} +-{0.5 * (rp[1] + rp[2]):.5f}  depth {rp[0] ** 2 * 1e6:7.0f} +-{2 * rp[0] * 0.5 * (rp[1] + rp[2]) * 1e6:3.0f} ppm  "
        f"a {m('a')[0]:.3f} inc {m('inc')[0]:.3f} c1 {m('c1')[0]:.2e} smult {m('scatter_mult')[0]:.3f}"
    )
    oj = top + "/orbit.json"
    if os.path.exists(oj) and top != base:
        d = json.load(open(oj))["detectors"]["mirimage"]
        line += f"  PASS chain/tau {d['chain_over_tau']:.1f} resid_step {d['residual_step']['largest_sigma']:.1f}"
    print(line)
