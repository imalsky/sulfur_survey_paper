"""The survey's 0.25 um bins (5-10 um, 352 out): fake transits with the ramp rate held and free. Factor = scatter of the fake depths over their fit error."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from b13 import *
def job(v):
    L=load(v); k=L["keep"]; t=L["t"][k]; f=np.where(L["optmask"],np.nan,L["opt"])[k].astype(float); D0=np.median(L["prod"][:,0])*1e-6; q0=shape(L,6.9,t,D0)[0]; q0/=q0.max(); dur=np.ptp(t[q0>.01])
    s=1.4826*np.nanmedian(abs(np.diff(f,axis=0)),0)/2**.5; m=pd.DataFrame(f).rolling(21,center=True,min_periods=5).median().to_numpy(); f=np.where(np.logical_or(abs(f-m)>5*s,np.logical_not(np.isfinite(f))),m,f)
    ed=np.arange(5,10.01,.25); w=L["wave"]; G=np.log(np.stack([(lambda y:y/np.median(y))(f[:,(w>=a)&(w<a+.25)&(L["x"]!=352)].sum(1)) for a in ed[:-1]],1)); G=G-shape(L,6.9,t,D0)[1][:,None]; xb=ed[:-1]-7.4
    def sc(d,e,o=0): r=d-np.polyval(np.polyfit(xb,d,o,w=1/e),xb); z=r/e; return np.sqrt(np.sum(z**2)/(20-o-1)), np.sqrt(np.sum(z[:10]**2)/(10-(o+1)/2)), np.sqrt(np.sum(z[10:]**2)/(10-(o+1)/2))
    W0,_=weights(L,t,0,D0); a,b=amp(G,W0); c=[]; r1m=[]
    y=G.mean(1)
    if L["ramp"]: cc=[((y-A@(N@(A.T@y)))**2).sum() for A,N,_ in W0]; r1m=[R1[int(np.argmin(cc))]]
    free,held=[],[]
    for kf in (-1.3,-1,-.7,-.4,.4,.7,1,1.3):
        qs=shape(L,6.9,t,D0,shift=kf*dur)[0]
        if qs.max()<=0 or (qs>.5*qs.max()).sum()<=.35*(q0>.5).sum(): continue
        free.append(sc(*amp(G,weights(L,t,kf*dur,D0)[0]),1)); held.append(sc(*amp(G,weights(L,t,kf*dur,D0,r1m or R1)[0],np.array(r1m)),1))
    F=np.array(free); H=np.array(held); return f"{v:10s} {len(F)} dips; rate free: median {np.median(F[:,0]):.2f} (range {F[:,0].min():.2f}-{F[:,0].max():.2f}), rms {np.sqrt(np.mean(F[:,0]**2)):.2f}, 5-7.5 um {np.sqrt(np.mean(F[:,1]**2)):.2f}, 7.5-10 um {np.sqrt(np.mean(F[:,2]**2)):.2f}; rate held: median {np.median(H[:,0]):.2f}"
if __name__=="__main__":
    for v in VISITS: print(job(v),flush=True)
