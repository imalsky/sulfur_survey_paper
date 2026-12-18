"""Print every column of MAST's product rows for program 1185 obs 2 NRCALONG uncal files (as query_mast.py selects)."""

from astroquery.mast import Observations

t = Observations.query_criteria(obs_collection="JWST", proposal_id="1185", dataRights="PUBLIC")
t = t[[str(i).startswith("jw01185-o002") for i in t["obs_id"]]]
prods = Observations.get_product_list(t)
sel = prods[
    [str(f).startswith("jw01185002") and str(f).endswith("_nrcalong_uncal.fits") for f in prods["productFilename"]]
]
print(prods.colnames)
for r in sel:
    print({c: r[c] for c in prods.colnames})
