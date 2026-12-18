"""Step across a row in wider blocks (24 rows each side): WASP-39b row 242 against HAT-P-12b and WASP-80b at row 242
and at their count-matched rows (logs/s3_splits.log B). Fixed and free r1 (s3_splits.Fit). Writes logs/blocks.csv.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s3_splits import PAPER, Fit, load  # noqa: E402

OUT = str(Path(__file__).resolve().parents[1] / "logs")
CASES = {
    "W39": [(242, "row 242")],
    "H12": [(242, "row 242"), (225, "count-matched per integration"), (259, "count-matched per group")],
    "W80": [(242, "row 242"), (245, "count-matched per integration")],
}
NB = 24
rows = []
for key, cases in CASES.items():
    opf, w, t, x = load(key)
    fz = Fit(t, key, np.ones(len(t), bool))
    for mm, lab in cases:
        for fr in (False, True):
            res = []
            for lo_r, hi_r in ((mm + 1, mm + NB), (mm - NB + 1, mm)):
                s = (x >= lo_r) & (x <= hi_r)
                lc = opf[:, s].sum(1)
                res.append(fz.fit_free_r1(lc, t[0]) if fr else fz.fit(lc))
            dd, ee = res[1][0] - res[0][0], np.hypot(res[0][1], res[1][1])
            pct, pcte = dd / res[0][0] * 100, ee / res[0][0] * 100
            rows.append((key, mm, lab, "free r1" if fr else "fixed r1", dd, ee, pct, pcte))
            print(
                f"  {key} row {mm} ({lab}, {'free' if fr else 'fixed'} r1): rows {mm - NB + 1}-{mm} "
                f"minus {mm + 1}-{mm + NB}: "
                f"{dd:6.0f}+-{ee:4.0f} ppm = {pct:+.2f} +- {pcte:.2f} % of depth",
                flush=True,
            )
ref = {fr: [r for r in rows if r[0] == "W39" and r[3] == fr][0] for fr in ("fixed r1", "free r1")}
print("\n  difference from WASP-39b row 242 in % of depth (errors combined):")
for r in rows:
    if r[0] == "W39":
        continue
    a = ref[r[3]]
    d, e = a[6] - r[6], np.hypot(a[7], r[7])
    print(f"  {r[0]} row {r[1]} ({r[2]}, {r[3]}): W39 minus this = {d:+.2f} +- {e:.2f} % ({d / e:+.1f} sigma)")
with open(f"{OUT}/blocks.csv", "w") as fo:
    fo.write("visit,row,case,baseline,red_minus_blue_ppm,err_ppm,pct_depth,pct_err\n")
    for r in rows:
        fo.write(",".join(str(v) if isinstance(v, (str, int)) else f"{v:.2f}" for v in r) + "\n")
