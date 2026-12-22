"""Every JWST observation within 1 arcmin of WASP-39 (public or not), by the astroquery interface query_mast.py uses."""
from astroquery.mast import Observations; from astropy.time import Time; import numpy as np
Observations.TIMEOUT=120
t=Observations.query_criteria(coordinates="217.326656 -3.444497",radius="0.02 deg",obs_collection="JWST"); print(len(t))
f=lambda x: "-" if np.ma.is_masked(x) else Time(float(x),format="mjd").iso[:16]
s=set()
for r in t: s.add((str(r["proposal_id"]),str(r["proposal_pi"])[:12],str(r["instrument_name"]),str(r["filters"]),str(r["target_name"]),f(r["t_min"]),f(r["t_max"]),f(r["t_obs_release"]),str(r["dataRights"]),str(r["intentType"]),str(r["obs_id"])[:14]))
for q in sorted(s): print(q)
