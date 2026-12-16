"""Fetch pscomppars columns needed for the sample cut."""

import urllib.parse, urllib.request

cols = (
    "pl_name,hostname,ra,dec,pl_bmassj,pl_bmassprov,pl_massj,pl_msinij,pl_ratdor,pl_orbsmax,st_rad,st_teff,"
    "pl_eqt,tran_flag,disc_facility,pl_radj"
)
q = f"select {cols} from pscomppars where tran_flag=1"
url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode({"query": q, "format": "csv"})
data = urllib.request.urlopen(url, timeout=120).read()
open("pscomppars_transiting.csv", "wb").write(data)
print(len(data))
