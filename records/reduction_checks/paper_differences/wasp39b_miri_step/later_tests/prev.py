"""All MIRI exposures of the 36 h before each LRS transit exposure (what lit the detector) and after the WASP-39 one."""
from astroquery.mast import Observations; from astropy.time import Time; Observations.TIMEOUT=200; import numpy as np
V={"W39":("2783",1),"W107":("1280",1),"W80":("1177",1),"H12":("1281",1),"HD209":("2667",51)}
for v,(p,o) in V.items():
    t=Observations.query_criteria(obs_collection="JWST",proposal_id=p); t=t[[str(i).startswith(f"jw0{p}-o{o:03d}") or str(i).startswith(f"jw0{p}{o:03d}001_04") for i in t["obs_id"]]]; t=t[[str(f).startswith("P750L") for f in t["filters"]]]
    t0=float(np.min(t["t_min"])); print("==",v,Time(t0,format="mjd").iso[:16],set(map(str,t["target_name"])))
    q=Observations.query_criteria(obs_collection="JWST",instrument_name="MIRI*",t_max=[t0-1.5,t0+.005]); s=set()
    for r in q: s.add((Time(float(r["t_min"]),format="mjd").iso[5:16],Time(float(r["t_max"]),format="mjd").iso[5:16],str(r["instrument_name"]),str(r["filters"]),str(r["target_name"])[:20],str(r["obs_id"])[:26],str(r["intentType"])[:3]))
    s=sorted(s,key=lambda a:a[1]); print(len(s)); [print("  ",a) for a in s[-14:]]
