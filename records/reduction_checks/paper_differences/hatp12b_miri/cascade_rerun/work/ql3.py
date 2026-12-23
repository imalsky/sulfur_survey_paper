from astroquery.mast import Observations as O
import json
want=dict([('jw04818-o009','TOI-1442'),('jw04818-o013','TOI-1075'),('jw04818-o011','TOI-561'),('jw01274-o012','GJ1132'),('jw04818-o005','TOI-1416'),('jw04818-o007','TOI-500'),('jw04818-o001','GJ-9827'),('jw01177-o006','HAT-P-26'),('jw01353-o005','WASP-17a'),('jw01353-o006','WASP-17b')])
out={}
for pid in('1274','4818','1177','1353'):
    t=O.query_criteria(obs_collection='JWST',proposal_id=pid,filters='P750L*')
    for r in t:
        k=r['obs_id'][:12]
        if k in want and r['calib_level']==3:
            p=O.get_product_list(r['obsid']); fs=sorted({(q['productFilename'],int(q['size'])) for q in p if q['productFilename'].endswith('rateints.fits') and '-seg' in q['productFilename']},key=lambda v:v[0])
            big=[f for f in fs if f[1]>2e7]; out[want[k]]=[f[0] for f in big]; print(want[k],len(big),sum(f[1] for f in big)/1e6,'MB',big[:1])
json.dump(out,open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work/blank_files.json','w'))
