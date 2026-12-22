import numpy as np, pandas as pd
R='/home/imalsky/VULCAN_Project/sulfur_survey_paper'
p=pd.read_csv(R+'/records/reduction_checks/soss_pilot/spectra/w96b_r26_o1.csv')
s=pd.read_csv(R+'/data/inhouse_reductions/WASP-96b_SOSS/spectrum/SOSS_ORDER1_R100.csv')
# pilot (raw ours, minus offset) vs published; survey R100 depth rebinned
pc=0.5*(p.wave_low+p.wave_hig).values
dp=p.depth_ppm_ours.values; ep=p.err_ppm_ours.values; dpub=p.depth_ppm_published.values
out=[]
for _,r in s.iterrows():
    m=(pc>=r.wave_low)&(pc<r.wave_hig)
    if m.sum()<2: continue
    w=1/ep[m]**2
    mine=np.sum(w*dp[m])/w.sum(); pub=np.sum(w*dpub[m])/w.sum(); err=1/np.sqrt(w.sum())
    sv=r['rp/rs']**2*1e6
    out.append((r.wave,mine,pub,sv,err))
o=np.array(out); lam=o[:,0]
d_ps=o[:,1]-o[:,3]; d_pub=o[:,2]-o[:,3]
for name,d in (('pilot-survey',d_ps),('published-survey',d_pub),('pilot-published',o[:,1]-o[:,2])):
    for lo,hi in ((0.85,1.7),(1.7,2.8)):
        m=(lam>=lo)&(lam<hi); print(name,lo,hi,'mean %.0f median %.0f ppm n=%d'%(d[m].mean(),np.median(d[m]),m.sum()))
    sl=np.polyfit(lam,d,1); print(name,'slope ppm/um %.0f'%sl[0])
