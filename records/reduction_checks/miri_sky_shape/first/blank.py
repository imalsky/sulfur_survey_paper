from astroquery.mast import Observations; Observations.TIMEOUT=300; import numpy as np
t=Observations.query_criteria(obs_collection="JWST",instrument_name="MIRI/SLITLESS",filters="P750L"); print(len(t))
def f(x):
    try: return float(x)
    except Exception: return np.nan
rows=[(f(r["t_exptime"]),r) for r in t]; rows.sort(key=lambda a:(np.isnan(a[0]),a[0]))
for e,r in rows:
    n=str(r["target_name"]).upper()
    if not e>3000 or any(k in n for k in ("BACK","BKG","BLANK","SKY","OFF")): print(r["proposal_id"],r["obs_id"],n,round(e) if e==e else "nan",f(r["t_min"]),round(f(r["s_ra"]),4),round(f(r["s_dec"]),4),r["dataRights"],r["calib_level"],r["intentType"])
