"""Write rscd_4groups.fits: jwst_miri_rscd_0022 (pmap 1535) with the SLITLESSPRISM FASTR1 row set to 4 groups in the
first integration and 4 in the others, Dyrek et al. 2024 Methods 1.2 ("the first four frames corresponding to the ones
affected by the RSCD effect were flagged"). Every other row is unchanged.

usage: python make_rscd.py   (CRDS_PATH set; writes rscd_4groups.fits beside this script)
"""

from pathlib import Path

from astropy.io import fits

SRC = Path("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_rscd_0022.fits")
OUT = Path(__file__).resolve().parent / "rscd_4groups.fits"
with fits.open(SRC) as h:
    t = h["RSCD_GROUP_SKIP"].data
    hit = [i for i, r in enumerate(t) if r["subarray"].strip() == "SLITLESSPRISM" and r["readpatt"].strip() == "FASTR1"]
    assert len(hit) == 1, hit
    print("pmap 1535 row:", t[hit[0]])
    t["group_skip1"][hit[0]] = 4
    t["group_skip"][hit[0]] = 4
    print("written row:", t[hit[0]])
    h[0].header["HISTORY"] = "SLITLESSPRISM FASTR1 set to 4 and 4 groups (Dyrek et al. 2024 Methods 1.2)"
    h.writeto(OUT, overwrite=True)
