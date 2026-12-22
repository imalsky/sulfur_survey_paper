"""Prediction test of 'Xue fitted a free exponential ramp': per channel, (ramp - linear) depth shift of ours vs
(Xue - ours linear); and the error ratio with the ramp. usage: ramp_pred.py JSONL"""
import json, sys
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl
_, dp, ep = fl.reference()
R = {}
for l in open(sys.argv[1]):
    x = json.loads(l); R[(x["label"], x["ch"])] = x
chs = sorted(c for (lab, c) in R if lab == "xue_free_ramp")
a, b, r = [], [], []
for c in chs:
    lin, rmp = R[("xue_free", c)], R[("xue_free_ramp", c)]
    a.append(rmp["depth_ppm"] - lin["depth_ppm"]); b.append(dp[c] - lin["depth_ppm"]); r.append(rmp["e_ppm"] / ep[c])
    print(f"ch {c:2d} ramp-lin {a[-1]:+7.1f}  Xue-lin {b[-1]:+7.1f}  e_lin {lin['e_ppm']:.1f} e_ramp {rmp['e_ppm']:.1f}  ramp err/Xue {r[-1]:.3f}  dlnZ {rmp['logz']-lin['logz']:+.2f}  A {rmp['med']['A']:+.2e} tau {rmp['med']['tau']:.3f}")
a, b, r = map(np.array, (a, b, r))
print(f"n {len(chs)}: mean ramp-lin {a.mean():+.1f}, mean Xue-lin {b.mean():+.1f}, corr {np.corrcoef(a, b)[0,1]:+.2f}; ramp err/Xue median {np.median(r):.3f}")
print(f"residual (Xue-lin) - (ramp-lin): mean {np.mean(b-a):+.1f}, rms {np.std(b-a):.1f}; Xue-lin rms {np.std(b):.1f}")
