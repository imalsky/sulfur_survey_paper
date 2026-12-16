"""Fetch transit ephemerides (pl_tranmid BJD, pl_orbper d) for transiting planets."""

import urllib.parse, urllib.request

q = "select pl_name,pl_tranmid,pl_orbper,pl_trandur from pscomppars where tran_flag=1"
url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode({"query": q, "format": "csv"})
open("ephem.csv", "wb").write(urllib.request.urlopen(url, timeout=120).read())
