"""Item 2 (a)/(b): summarize fit_recipe.py results against Xue's pinned Eureka! reference (the pass-bar copy).

For each label: per-channel depth error / Xue error (median, range), depth offset vs Xue (pass-bar weighting with
the label's own errors), and paired ratios/shifts against another label.
usage: summarize_a.py JSONL LABEL[:PAIRLABEL] ...
"""
import json
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl  # noqa: E402

rows = [json.loads(x) for x in open(sys.argv[1])]
_, d_pub, e_pub = fl.reference()


def get(label):
    r = {x["ch"]: x for x in rows if x["label"] == label}
    chs = sorted(r)
    return chs, np.array([r[c]["depth_ppm"] for c in chs]), np.array([r[c]["e_ppm"] for c in chs]), r


for arg in sys.argv[2:]:
    lab, _, pair = arg.partition(":")
    chs, d, e, r = get(lab)
    if not chs:
        print(f"{lab}: no rows")
        continue
    ix = np.array(chs)
    ratio = e / e_pub[ix]
    w = 1 / (e**2 + e_pub[ix] ** 2)
    off = np.sum(w * (d - d_pub[ix])) / np.sum(w)
    chi = np.sum(w * (d - d_pub[ix] - off) ** 2) / max(1, len(d) - 1)
    offe = np.sqrt(max(chi, 1) / np.sum(w))
    sm = np.median([r[c]["med"]["sm"] for c in chs])
    line = (f"{lab:22s} n {len(chs):2d}  err/Xue median {np.median(ratio):.3f} ({ratio.min():.3f}-{ratio.max():.3f})  "
            f"offset vs Xue {off:+6.1f} +- {offe:.1f} ppm  median scatter_mult {sm:.3f}")
    if pair:
        c2, d2, e2, _ = get(pair)
        com = sorted(set(chs) & set(c2))
        a = np.array([e[chs.index(c)] for c in com]) / np.array([e2[c2.index(c)] for c in com])
        dd = np.array([d[chs.index(c)] for c in com]) - np.array([d2[c2.index(c)] for c in com])
        line += f"  | vs {pair}: err ratio median {np.median(a):.3f} ({a.min():.3f}-{a.max():.3f}), depth shift mean {np.mean(dd):+.1f} (sd {np.std(dd):.1f}) ppm, n {len(com)}"
    print(line)
