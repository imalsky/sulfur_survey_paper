"""Print the number and total size of the science uncal files of each JWST visit (MAST query only, no download)."""

import sys

import numpy as np
from astroquery.mast import Observations

Observations.TIMEOUT = 120
MIN_SCIENCE_BYTES = 10**8
for arg in sys.argv[1:]:
    prog, obs, label = arg.split(":")
    try:
        t = Observations.query_criteria(obs_collection="JWST", proposal_id=prog, dataRights="PUBLIC")
        t = t[[str(i).startswith(f"jw0{prog}-o{int(obs):03d}") for i in t["obs_id"]]]
        prods = Observations.get_product_list(t)
        keep = [
            str(f).startswith(f"jw0{prog}{int(obs):03d}") and str(f).endswith("_uncal.fits")
            for f in prods["productFilename"]
        ]
        sel = prods[keep]
        sel = sel[[int(s) > MIN_SCIENCE_BYTES for s in sel["size"]]]
        _, first = np.unique(sel["productFilename"], return_index=True)
        sel = sel[sorted(first)]
        dets = sorted({str(f).rsplit("_", 2)[1] for f in sel["productFilename"]})
        by = {
            d: sum(int(s) for f, s in zip(sel["productFilename"], sel["size"]) if f"_{d}_uncal" in str(f)) / 1e9
            for d in dets
        }
        print(
            f"{label:28s} {prog}/{obs}: {len(sel):3d} files, {sum(by.values()):6.1f} GB  "
            + " ".join(f"{d}={v:.1f}" for d, v in by.items()),
            flush=True,
        )
    except Exception as e:  # report and go on: one failed query must not hide the others
        print(f"{label:28s} {prog}/{obs}: QUERY FAILED {type(e).__name__}: {str(e)[:120]}", flush=True)
