"""Alternative-grid limb darkening on the sci bin edges: differential Delta u = u(grid) - u(mps1), nearest node, both from
scratch/ld_grids/coeffs.py (Eureka!'s own generate_LD path, grids on disk, no download). Saved per visit/order.
usage: ld_alt.py TARGET ORDER
"""
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ld_grids")
import coeffs as K  # noqa: E402
import rb  # noqa: E402

tgt, order = sys.argv[1:3]
v = rb.load(tgt, order)
p = rb.PAPER
import pandas as pd  # noqa: E402

pp = pd.read_csv(p / "records/planet_parameters/reduction_params.csv").set_index("pl_name")
name = tgt.replace("_SOSS", "")
row = pp.loc[name.replace("-", "-", 1).replace("WASP-", "WASP-")] if name in pp.index else None
if row is None:
    cand = [i for i in pp.index if i.replace(" ", "") == name]
    row = pp.loc[cand[0]]
star = (float(row.st_teff), float(row.st_logg), float(row.st_met))
edges = np.append(v["lo"], v["hi"][-1])
assert np.allclose(edges[1:-1], v["hi"][:-1], atol=2e-6)
mode = "SOSS1" if order == "order1" else "SOSS2"
out = {"star": np.array(star)}
for var in ["mps1", "stagger", "kurucz", "mps2"]:
    u = K.coefficients(star, mode, edges, var)
    out[var] = u[:-1]
    print(tgt, order, var, u[:-1].mean(0).round(4), flush=True)
np.savez(f"{rb.OUT}/ldalt_{tgt}_{order}.npz", **out)
