import numpy as np, rob, glob, pandas as pd
T="HD189733b_F322W2"
d=rob.load_visit(T); dp,ep=rob.production(d)
print(d['ramp_start'])
# production r0 r1 per channel
fs=sorted(glob.glob(f"{rob.DATA}/{T}/nrcalong/Stage5_sci/chunk*/S5_*/ap*/S5_emcee_fitparams_ch*.csv"))
pr={}
for f in fs:
    t=pd.read_csv(f).set_index("Parameter"); ch=int(f.rsplit("_ch",1)[1].split(".")[0]); pr[ch]=(t.loc["r0","50th"],t.loc["r1","50th"],t.loc["rp","50th"]**2*1e6)
for k in range(0,47,5):
    # fit and print params
    r=rob.fit_channel(d['time'],d['flux'][k],d['err'][k],d['mask'][k],d['clips'],d['orbit'],d['ld'][k],ramp=d['ramp_start'],rp0=np.sqrt(dp[k]/1e6))
    print(k,round(d['wave'][k],2),'prod depth',round(dp[k],1),'lsq',round(r['depth'],1),'r1 lsq',round(r['r1'],1),'bound',r['at_bound'],'| prod r0,r1',np.round(pr[k][:2],4))
