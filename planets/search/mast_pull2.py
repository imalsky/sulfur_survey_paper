"""Pull all JWST NIRSpec-slit and NIRCam-grism observations with relevant filters, any dataproduct_type."""
import collections
from astroquery.mast import Observations
Observations.TIMEOUT = 180
out = []
for inst, filts in [("NIRSPEC/SLIT", ["F290LP;G395H", "F290LP;G395M", "CLEAR;PRISM"]),
                    ("NIRCAM/GRISM", ["F444W;GRISMR", "F322W2;GRISMR", "F356W;GRISMR", "F444W;GRISMC", "F322W2;GRISMC"])]:
    for f in filts:
        r = Observations.query_criteria(obs_collection="JWST", instrument_name=inst, filters=f)
        print(inst, f, len(r), collections.Counter(r["dataproduct_type"]).most_common(), flush=True)
        r.write(f"mast_{inst.replace('/','_')}_{f.replace(';','_')}.csv", format="csv", overwrite=True)
