"""Download the NRS1 x1dints files of one JWST NIRSpec observation (to time a transit from the pipeline spectra)."""

import sys
from astroquery.mast import Observations

Observations.TIMEOUT = 120
prog, obs, outdir = sys.argv[1], int(sys.argv[2]), sys.argv[3]
t = Observations.query_criteria(
    obs_collection="JWST", proposal_id=prog, instrument_name="NIRSPEC/SLIT", dataRights="PUBLIC"
)
t = t[[str(i).startswith(f"jw0{prog}-o{obs:03d}") for i in t["obs_id"]]]
p = Observations.get_product_list(t)
sel = p[
    [str(f).startswith(f"jw0{prog}{obs:03d}") and str(f).endswith("_nrs1_x1dints.fits") for f in p["productFilename"]]
]
for r in sel:
    print(r["productFilename"], r["size"])
Observations.download_products(sel, download_dir=outdir, flat=True, cache=True)
