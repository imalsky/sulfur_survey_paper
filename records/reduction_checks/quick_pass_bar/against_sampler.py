"""Least-squares fits of both bin grids (code/reduction_pipeline/least_squares_fit.py) against the sampled fits on disk.

    against_sampler.py TARGET OUT_DIR      (Eureka! Python -B -E -s; products are read only)

A visit with an exponential ramp is fitted here without it, to show why such a visit keeps the sampler. Needs the visit's
Stage5_sci and Stage5_pub folders. table.log holds the result on every visit.
"""
import glob, json, sys
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path[:0] = [P + "/code/reduction_pipeline"]
import pandas as pd
import compare as C, least_squares_fit as L
target, out = sys.argv[1:3]
top = C.topdir_of(target)
res = {}
orbit = json.loads((top / "orbit.json").read_text())["detectors"]
for det in C.detectors(target):
    s = C.load_settings(target, det)
    ramp, s["ramp"] = s["ramp"], False
    for v in ("sci", "pub"):
        if v == "pub" and s["not_compared"]:
            continue
        rows = []
        for f in glob.glob(str(top / det / f"Stage5_{v}" / "chunk*" / "S5_*" / "*" / "S5_emcee_fitparams_ch*.csv")):
            q = pd.read_csv(f).set_index("Parameter")
            rows.append(dict(ch=int(f.rsplit("_ch", 1)[1].split(".")[0]), rp=q.loc["rp", "50th"], err_lo=q.loc["rp", "50th"] - q.loc["rp", "16th"], err_hi=q.loc["rp", "84th"] - q.loc["rp", "50th"], scatter_mult=q.loc["scatter_mult", "50th"]))
        if not rows:
            continue
        em = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
        ls = L.fit_channels(s, top, v, orbit[det])
        shift = (ls.rp - em.rp) / (0.5 * (em.err_lo + em.err_hi))
        ratio = ls.err_lo * 2 / (em.err_lo + em.err_hi)
        res[f"{det} {v}"] = dict(ramp=ramp, n=len(em), worst=float(shift.abs().max()), bias=float(shift.mean()), rlo=float(ratio.min()), rhi=float(ratio.max()), sm=float((ls.scatter_mult/em.scatter_mult).median()))
        json.dump(res, open(f"{out}/{target}.json", "w"))
