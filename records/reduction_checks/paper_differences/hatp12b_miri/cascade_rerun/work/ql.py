from astroquery.mast import Observations as O
for kw in (dict(proposal_id=['6215','6215*']),dict(target_name=['HAT-P-12','HAT-P-12b','HATP12','HAT-P-12B'],t_min=[60700,60900]),dict(coordinates='13h57m33.48s +43d29m36.7s',radius='0.01 deg',instrument_name='MIRI*')):
    try:
        t=O.query_criteria(obs_collection='JWST',**kw)
        for r in t: print(r['proposal_id'],r['obs_id'],r['target_name'],r['instrument_name'],r['filters'],r['t_min'],r['t_obs_release'],r['calib_level'])
    except Exception as e: print(kw,e)
    print('--')
