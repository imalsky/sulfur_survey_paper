import numpy as np, pandas as pd, rb
S={"HAT-P-12b":"hatp12b","WASP-39b":"w39b","WASP-166b":"w166b","WASP-96b":"w96b","TOI-1130b":"toi1130b","WASP-107b":"w107b"}
for k,b in S.items():
    v=rb.load(k+'_SOSS','order1')
    sv=pd.read_csv(f'/home/imalsky/VULCAN_Project/vulcan-retrieval/data/survey/{b}/SOSS_ORDER1_R100.csv',index_col=0)
    d=np.array([np.min(np.abs(v['wave']-w)) for w in sv['wave']])
    bad=np.flatnonzero(d>1e-6)
    print(k,len(sv),'unmatched',[(round(sv['wave'].iloc[i],5),round(d[i],5), round(sv['wave_low'].iloc[i],4),round(sv['wave_hig'].iloc[i],4)) for i in bad], 'in-house bins >=1.02:',int((v['wave']>=1.02).sum()), 'in-house max', round(float(v['wave'].max()),4), 'survey max', round(float(sv['wave'].max()),4))
