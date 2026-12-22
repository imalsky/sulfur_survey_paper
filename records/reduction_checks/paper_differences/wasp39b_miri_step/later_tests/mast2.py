from astroquery.mast import Observations; Observations.TIMEOUT=120
t=Observations.query_criteria(obs_collection="JWST",proposal_id="2783"); 
for r in t: print(r["obs_id"],r["target_name"],r["filters"],r["instrument_name"],round(float(r["s_ra"]),5),round(float(r["s_dec"]),5),r["t_exptime"],r["calib_level"])
p=Observations.get_product_list(t); seen=set()
for q in p:
    f=str(q["productFilename"])
    if f.endswith("uncal.fits") and f not in seen: seen.add(f); print(f,q["size"])
