import csv
r=list(csv.DictReader(open('/home/imalsky/tmp/miri_sky_check/out/lrs.csv')))
from collections import Counter
print(Counter(x['exsegtot'] for x in r))
for x in r:
    if x['fileSetName'][:10] in('jw07487007','jw07487008','jw01536028','jw07487011','jw01281001','jw08414003','jw06623001','jw07487010','jw07487005','jw01033003'): print(x['fileSetName'],x['exsegnum'],x['exsegtot'],x['ngroups'],x['nints'],x['targname'],x['date_beg'])
