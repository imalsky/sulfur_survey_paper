"""Extract 0.25um bin light curves (native cadence), clipped, with design functions; save npz."""
import sys; sys.path.insert(0,'/scratch/imalsky/miri_err_review')
from rl import *
import csv
for v in VISITS:
    L=load(v); k=L["keep"]; t=L["t"][k]; f=np.where(L["optmask"],np.nan,L["opt"])[k].astype(float); D0=np.median(L["prod"][:,0])*1e-6
    s=1.4826*np.nanmedian(abs(np.diff(f,axis=0)),0)/2**.5; m=pd.DataFrame(f).rolling(21,center=True,min_periods=5).median().to_numpy()
    bad=np.logical_or(abs(f-m)>5*s,np.logical_not(np.isfinite(f))); f=np.where(bad,m,f)
    ed=np.arange(5,10.01,.25); w=L["wave"]; Y=[];nr=[]
    for a in ed[:-1]:
        i=(w>=a)&(w<a+.25)&(L["x"]!=352); y=f[:,i].sum(1); Y.append(np.log(y/np.median(y))); nr.append(i.sum())
    Y=np.stack(Y,1); fl=np.array([np.median(f[:,(w>=a)&(w<a+.25)&(L["x"]!=352)].sum(1)) for a in ed[:-1]])
    l0=np.stack([shape(L,a+.125,t,D0)[1] for a in ed[:-1]],1)
    q0=shape(L,6.9,t,D0)[0]; dur=np.ptp(t[q0/q0.max()>.01])
    KF=(-1.3,-1,-.7,-.4,.4,.7,1,1.3); fin=np.arange(-2.6,2.61,.1)
    Q=np.stack([shape(L,6.9,t,D0,shift=x*dur)[0] for x in fin],1); ok=[(Q[:,j]>.5*Q[:,j].max()).sum()>.35*(q0>.5*q0.max()).sum() if Q[:,j].max()>0 else False for j in range(len(fin))]
    p=P+f"data/inhouse_reductions/{v}_MIRI_LRS/spectrum/"; c=pd.read_csv(p+'MIRI_LRS_MIRIMAGE_R100.csv',index_col=0); T=pd.read_csv(p+'MIRI_LRS_MIRIMAGE_R100_total_err.csv',index_col=0)
    c=c[(c.wave>5)&(c.wave<10)]; T=T[(T.wave>5)&(T.wave<10)]
    pe=(c['rp/rs']*(c['rp/rs_err_low']+c['rp/rs_err_hih'])*1e6).values; te=(T['rp/rs']*(T['rp/rs_err_low']+T['rp/rs_err_hih'])*1e6).values
    # Stage 5 multiplier
    sm=[]
    for g in sorted(glob.glob(P+f"data/inhouse_reductions/{v}_MIRI_LRS/mirimage/Stage5_sci/chunk*/S5_*/ap*/S5_emcee_fitparams_ch*.csv")):
        q=pd.read_csv(g).set_index("Parameter"); sm.append(q.loc["scatter_mult","50th"] if "scatter_mult" in q.index else np.nan)
    np.savez(v+'.npz',t=t,Y=Y-l0,l0=l0,q0=q0,Q=Q[:,ok],fin=fin[ok],dur=dur,D0=D0,ramp=L["ramp"],pe=pe,te=te,pd_=(c['rp/rs']**2*1e6).values,wc=c.wave.values,nr=nr,fl=fl,sm=sm)
    print(v,len(t),'dt s %.1f'%(np.median(np.diff(t))*86400),'span h %.2f dur h %.2f'%(np.ptp(t)*24,dur*24),'t0 frac',round((t[np.argmax(q0)]-t[0])/np.ptp(t),2),'shifts',fin[ok].round(1).min(),fin[ok].max().round(1),'ramp',L["ramp"],'nbins prod',len(pe),'pe',pe.round(0)[:3],'te/pe med %.2f'%np.median(te/pe),'mult',np.round(np.percentile(sm,[0,50,100]),2),flush=True)
