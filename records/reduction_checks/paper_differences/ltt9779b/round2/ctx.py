"""The NRS2 reference files each cached CRDS context would give this visit, and which reference pixels their masks keep."""
import os
os.environ.update(CRDS_PATH="/scratch/imalsky/crds_cache", CRDS_SERVER_URL="https://jwst-crds.stsci.edu", CRDS_READONLY_CACHE="1")
import glob, re
import crds, numpy as np
from astropy.io import fits
U = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/uncal5/jw03231001001_04102_00001-seg005_nrs2_uncal.fits"
from stdatamodels.jwst import datamodels
with datamodels.open(U) as m: hdr = m.get_crds_parameters()
for c in sorted(os.path.basename(p) for p in glob.glob("/scratch/imalsky/crds_cache/mappings/jwst/jwst_1*.pmap")):
    try: r = crds.getrecommendations(hdr, reftypes=["mask", "superbias", "linearity", "saturation", "gain", "readnoise"], context=c, ignore_cache=False)
    except Exception as e: print(c, "not available:", str(e)[:90]); continue
    print(c, {k: re.sub(r"jwst_nirspec_|\.fits", "", str(x)) for k, x in r.items()})
for f in sorted(glob.glob("/scratch/imalsky/crds_cache/references/jwst/nirspec/jwst_nirspec_mask_*.fits")):
    h = fits.open(f); H = h[0].header
    if H.get("DETECTOR") != "NRS2": continue
    d = h["DQ"].data; dd = {r["NAME"]: int(r["VALUE"]) for r in h["DQ_DEF"].data} if "DQ_DEF" in h else {}
    s = d[968:1000] if d.shape[0] == 2048 else d
    ref = np.r_[0:4, 2044:2048]; q = s[:, ref]; bad = dd.get("DO_NOT_USE", 1); rp = dd.get("REFERENCE_PIXEL")
    print(os.path.basename(f), d.shape, "reference pixels kept by column", ((q & bad) == 0).sum(0), "flagged as reference", (q & rp > 0).sum(0) if rp else None, H.get("USEAFTER"), H.get("SUBARRAY"))
