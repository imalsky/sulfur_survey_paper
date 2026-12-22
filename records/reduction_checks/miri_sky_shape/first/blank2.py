from astroquery.mast import Observations; Observations.TIMEOUT=300; import numpy as np, collections
t=Observations.query_criteria(obs_collection="JWST",instrument_name="MIRI/SLITLESS",filters="P750L")
def f(x):
    try: return float(x)
    except Exception: return np.nan
d=collections.defaultdict(list)
for r in t: d[(str(r["proposal_id"]),str(r["target_name"]),str(r["obs_id"])[:10],str(r["dataRights"]))].append((f(r["t_exptime"]),f(r["t_min"]),str(r["obs_id"]),str(r["obs_title"])[:50]))
for k,v in sorted(d.items(),key=lambda a:a[1][0][1]):
    m=min(x[0] for x in v)
    if m<3000 or any(q in k[1].upper() for q in ("BACK","BKG","BLANK","SKY","OFF","BG")) : print(k,len(v),"exp %.0f-%.0f s"%(m,max(x[0] for x in v)),"mjd %.2f"%v[0][1],v[0][2],v[0][3])
