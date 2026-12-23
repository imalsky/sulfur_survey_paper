"""Download one uncal segment of a visit. usage: probe_dl.py PROG OBS SEGTAG OUTDIR (SEGTAG e.g. seg007)"""
import sys

from astroquery.mast import Observations

prog, obs, seg, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
t = Observations.query_criteria(obs_collection="JWST", proposal_id=prog, dataRights="PUBLIC")
t = t[[str(i).startswith(f"jw0{prog}-o{obs:03d}") for i in t["obs_id"]]]
p = Observations.get_product_list(t)
sel = p[[str(f).startswith(f"jw0{prog}{obs:03d}") and str(f).endswith(f"-{seg}_nrcalong_uncal.fits")
         for f in p["productFilename"]]]
_, first = __import__("numpy").unique(sel["productFilename"], return_index=True)
sel = sel[sorted(first)]
print(list(sel["productFilename"]), list(sel["size"]))
Observations.download_products(sel, download_dir=out, flat=True)
