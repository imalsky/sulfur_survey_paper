"""List (and optionally download) science uncal files of one JWST program/observation from MAST."""
import sys
from astroquery.mast import Observations

Observations.TIMEOUT = 120
MIN_SCIENCE_BYTES = 10**8  # science uncal files are about 1 GB, TA files under 1 MB
prog, obs, outdir = sys.argv[1], int(sys.argv[2]), sys.argv[3]
do_download = len(sys.argv) > 4 and sys.argv[4] == "download"
tag = f"jw0{prog}{obs:03d}"
t = Observations.query_criteria(obs_collection="JWST", proposal_id=prog,
                                instrument_name="NIRSPEC/SLIT", dataRights="PUBLIC")
t = t[[str(i).startswith(f"jw0{prog}-o{obs:03d}") for i in t["obs_id"]]]
prods = Observations.get_product_list(t)
keep = [str(f).endswith("_uncal.fits") and str(f).startswith(tag) and "-seg" in str(f)
        for f in prods["productFilename"]]
sel = prods[keep]
sel = sel[[int(s) > MIN_SCIENCE_BYTES for s in sel["size"]]]  # drops the small target-acquisition files
for r in sel:
    print(r["productFilename"], r["size"])
print("total bytes", sum(int(s) for s in sel["size"]))
if do_download:
    Observations.download_products(sel, download_dir=outdir, flat=True, cache=True)
