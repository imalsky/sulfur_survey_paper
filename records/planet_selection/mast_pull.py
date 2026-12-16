"""Pull JWST time-series-like observations from MAST CAOM (whole-sky), save as CSV."""

import csv, sys, time
from astroquery.mast import Observations

Observations.TIMEOUT = 120
# discover instrument names first
res = Observations.query_criteria(obs_collection="JWST", dataproduct_type="timeseries")
print("timeseries rows:", len(res))
import collections

print(collections.Counter(zip(res["instrument_name"])).most_common(30))
res.write("mast_timeseries_all.csv", format="csv", overwrite=True)
