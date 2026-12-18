"""Download the MAST level-3 white-light table (_whtlt.ecsv) of one JWST observation: its integration times.

usage: fetch_whtlt.py PROGRAM OBS OUTDIR
"""

import sys

from astroquery.mast import Observations

Observations.TIMEOUT = 120
prog, obs, outdir = sys.argv[1], int(sys.argv[2]), sys.argv[3]
t = Observations.query_criteria(obs_collection="JWST", proposal_id=prog, dataRights="PUBLIC")
t = t[[str(i).startswith(f"jw0{prog}-o{obs:03d}") for i in t["obs_id"]]]
p = Observations.get_product_list(t)
sel = p[[str(f).endswith("_whtlt.ecsv") for f in p["productFilename"]]]
if len(sel) != 1:
    raise SystemExit(f"expected one _whtlt.ecsv product for {prog}/{obs}, found {list(sel['productFilename'])}")
print(sel["productFilename"][0], sel["size"][0])
Observations.download_products(sel, download_dir=outdir, flat=True, cache=True)
