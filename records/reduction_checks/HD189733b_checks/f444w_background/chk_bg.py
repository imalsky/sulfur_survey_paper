import numpy as np
d = np.load('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/outbg/seg001.npz')
raw = d['raw']
cols = [0, 300, 600, 900, 1100, 1200, 1250]
print('col idx      ', cols)
print('raw flux     ', np.round(np.nanmedian(raw, 0)[cols], 0))
print('rowoff box   ', np.round(np.nanmedian(d['rowoff_box'], 0)[cols], 2))
for k in ('eu', 'zh', 'row_eu', 'col_zh', 'eu0'):
    print('bgbox %-7s' % k, np.round(np.nanmedian(d['bgbox_' + k], 0)[cols], 2))
