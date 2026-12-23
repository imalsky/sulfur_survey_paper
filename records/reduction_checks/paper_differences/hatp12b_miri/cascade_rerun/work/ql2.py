from astroquery.mast import Observations as O
for pid in('1846','1274','2708','3730','1281','1353','2084','4818','5191','1177','2783','3784'):
    t=O.query_criteria(obs_collection='JWST',proposal_id=pid,filters='P750L*')
    for r in t: print(r['proposal_id'],r['obs_id'],r['target_name'],r['filters'],round(float(r['t_min']),2),round((float(r['t_max'])-float(r['t_min']))*24,1),'h',r['calib_level'],r['dataRights'])
