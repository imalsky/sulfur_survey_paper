"""Is the leading row mode the same pattern in the five visits? And the row depth residuals?"""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *; from scipy.signal import savgol_filter
rows=np.arange(222,392); np.set_printoptions(linewidth=230,precision=1,suppress=True); LD={}; TS={}; D={}
for v in VISITS:
    L=load(v); k=L["keep"]; t=L["t"][k]; ii=[int(np.flatnonzero(L["x"]==r)[0]) for r in rows]; f=np.where(L["optmask"],np.nan,L["opt"])[k][:,ii]
    f=f/np.nanmedian(f,0); s=1.4826*np.nanmedian(abs(np.diff(f,axis=0)),0)/2**.5
    m=pd.DataFrame(f).rolling(21,center=True,min_periods=5).median().to_numpy(); f=np.where(np.logical_or(abs(f-m)>5*s,np.logical_not(np.isfinite(f))),m,f)
    g=f/f.mean(1,keepdims=True); g=g-savgol_filter(g,9,2,axis=1); dt=np.median(np.diff(t))*1440; nb=max(1,int(round(7/dt))); n=len(g)//nb; b=g[:n*nb].reshape(n,nb,-1).mean(1); b=b-b.mean(0); z=b/(s/np.sqrt(nb))
    U,S,Vt=np.linalg.svd(z[:,5:-5],full_matrices=False); a=Vt[0]*s[5:-5]; u=U[:,0]; sg=np.sign(np.corrcoef(u,np.arange(n))[0,1]); LD[v]=sg*a*S[0]*np.ptp(u)*1e6; TS[v]=sg*u/np.ptp(u)
    r=np.load(W+f"rowdepth_{v}_opt.npy"); d=np.interp(rows,r[:,0],r[:,1]); D[v]=(d-savgol_filter(d,9,2))[5:-5]
R=rows[5:-5]; ok=R!=352
print("correlation of the leading mode's row pattern between visits (ppm loadings)"); print(pd.DataFrame(LD)[ok].corr().round(2))
print("correlation of row depth residuals between visits"); print(pd.DataFrame(D)[ok].corr().round(2))
print("depth residual against own leading mode:",{v:round(float(np.corrcoef(D[v][ok],LD[v][ok])[0,1]),2) for v in VISITS})
alt=(-1.)**R
for v in VISITS: print(v,"amplitude of mode start-to-end, ppm rms",round(np.std(LD[v])),"; mean of loading x (-1)^row in 10-row blocks:",np.array([np.mean((LD[v]*alt)[i:i+10]) for i in range(0,160,10)]).round(0).astype(int)); print("    time shape (12 pts)",np.interp(np.linspace(0,1,12),np.linspace(0,1,len(TS[v])),TS[v]).round(2))
print("rows 345-360 loadings"); 
for v in VISITS: print(v,LD[v][(R>=345)&(R<=360)].round(0).astype(int))
np.savez(W+"b10.npz",rows=R,**{"L_"+v:LD[v] for v in VISITS},**{"D_"+v:D[v] for v in VISITS})
