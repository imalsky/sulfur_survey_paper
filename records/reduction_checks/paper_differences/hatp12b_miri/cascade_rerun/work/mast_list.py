from astroquery.mast import Observations as O
t=O.query_criteria(obs_collection="JWST",proposal_id="1281",instrument_name="MIRI*")
for r in t: print(r['obs_id'],r['target_name'],r['filters'],r['t_min'],r['t_max'],r['dataproduct_type'],r['calib_level'])
s=t[[('p750l' in str(x).lower()) for x in t['obs_id']]]
p=O.get_product_list(s)
seen=set()
for r in p:
    f=r['productFilename']
    if f in seen: continue
    seen.add(f)
    if any(k in f for k in ('rateints','calints','uncal','x1dints','crfints')) : print(f, round(r['size']/1e6,1))
