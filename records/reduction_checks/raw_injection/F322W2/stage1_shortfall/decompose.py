"""Split the compare's recovered/intended ratio into factors (in-transit integrations, pixels with a rate in both).

usage: decompose.py VARIANT    (inj or ideal, against orig)
rate = CDS (last minus first group over 3 group times) unless named jwst. Sums over each entry's injected rows.
  got_jwst/got_cds   ramp-fit transfer of the injected change (jwst rate against CDS of the injected ramps)
  got_cds/A_tool     injected change against what the tool meant to scale: (f-1)(L - per-group off-trace median),
                     L the linearized ramp before dark subtraction (tool fidelity: linearization point, rounding)
  A_tool/A_nodark    the tool scales each pixel's dark charge too (after dark subtraction it is not in the intent)
  A_nodark/B_cds     per-group off-trace median (tool) against the off-trace median of the rate image (compare)
  B_cds/B_jwst       the intent with jwst rates against CDS rates
"""

import sys
from pathlib import Path
import numpy as np

V = sys.argv[1]
src = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/analyze.py").read()
sys.argv = [sys.argv[0], "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work", V]
exec(src.split('print("pixels without')[0])
TG = 0.681


def load(v, tag):
    return np.asarray(np.load(W / v / "dump" / f"{tag}_sci.npy", mmap_mode="r")[use])


Lo, Lv = load("orig", "06_linearity"), load(V, "06_linearity")
Jo, Jv = load("orig", "08_jump"), load(V, "08_jump")
Ro, Rv = _r0, _r1
cds = lambda x: (x[:, -1] - x[:, 0]) / (3 * TG)
S = dict(got_jwst=0.0, got_cds=0.0, A_tool=0.0, A_nodark=0.0, B_cds=0.0, B_jwst=0.0)
for j, c in enumerate(col):
    g = GOOD[:, inj[j], c]
    w = (fu[:, j] - 1)[:, None]
    lo, jo = Lo[:, :, :, c].astype(np.float64), Jo[:, :, :, c].astype(np.float64)
    S["got_jwst"] += np.sum(np.where(g, Rv[:, inj[j], c] - Ro[:, inj[j], c], 0))
    S["got_cds"] += np.sum(np.where(g, cds(Jv[:, :, inj[j], c].astype(np.float64) - jo[:, :, inj[j]]), 0))
    lev_l = np.median(lo[:, :, ref[j]], axis=2)[:, :, None]
    S["A_tool"] += np.sum(np.where(g, w * cds(lo[:, :, inj[j]] - lev_l), 0))
    lev_j = np.median(jo[:, :, ref[j]], axis=2)[:, :, None]
    S["A_nodark"] += np.sum(np.where(g, w * cds(jo[:, :, inj[j]] - lev_j), 0))
    rc = np.where(GOOD[:, :, c], cds(jo), np.nan)
    S["B_cds"] += np.sum(np.where(g, w * (rc[:, inj[j]] - np.nanmedian(rc[:, ref[j]], axis=1)[:, None]), 0))
    rj = Ro[:, :, c].astype(np.float64)
    S["B_jwst"] += np.sum(np.where(g, w * (rj[:, inj[j]] - np.nanmedian(rj[:, ref[j]], axis=1)[:, None]), 0))
k = ["got_jwst", "got_cds", "A_tool", "A_nodark", "B_cds", "B_jwst"]
print(
    V,
    " ".join(f"{a}/{b} {S[a] / S[b]:.6f}" for a, b in zip(k[:-1], k[1:])),
    f"| product got_jwst/B_jwst {S['got_jwst'] / S['B_jwst']:.6f}",
)
