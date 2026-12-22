from astroquery.mast import MastMissions
m=MastMissions(mission='jwst')
t=m.query_criteria(exp_type='MIR_LRS-SLITLESS',productLevel='1b',limit=5000,select_cols=['ArchiveFileID','fileSetName','program','observtn','visit','targprop','targname','targ_ra','targ_dec','date_beg','ngroups','nints','exsegnum','exsegtot','bkgdtarg','targtype','obslabel','effexptm','duration','access','title','exposure','visitgrp','seq_id','act_id'])
print(len(t)); t.write('/home/imalsky/tmp/miri_sky_check/out/lrs.csv',overwrite=True)
t.sort('date_beg')
seen=set()
for r in t:
    k=str(r['fileSetName'])
    if k in seen: continue
    seen.add(k)
    print(k,r['targprop'],r['date_beg'][:19] if r['date_beg'] else None,r['ngroups'],r['nints'],r['bkgdtarg'],r['obslabel'],r['effexptm'],r['access'])
