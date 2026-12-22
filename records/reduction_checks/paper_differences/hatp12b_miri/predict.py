"""Blind choice of start cut and time order for the CASCADe rebuild of HAT-P-12b MIRI.
Held-out blocks of out-of-transit data (common to every setting: integrations >= 200) are predicted from a fit to the rest,
transit depth free. No published depth is read here. Score per channel and block: (mean residual)^2 / (sigma^2/len),
sigma from first differences, 1 = photon noise. PRIMARY: 40-integration blocks, mean over the 25 published bins; the
setting with the lowest score pooled over box/optimal wins. Secondary: 80-integration blocks, and per-point chi2.
usage: predict.py NPROC"""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hatp12b")
import itertools, numpy as np
from multiprocessing import Pool
import engine as E, lcs, pandas as pd
ORB=E.orbit(); LC={k:lcs.build(k,cascade=True) for k in ("stdspec","optspec")}; t=LC["stdspec"]["t"]; NT=len(t)
U=E.ld_for(LC["stdspec"]["wave"]); LCM=E.cascade_lc_models(t,U,ORB,0.1365); NW=len(U)
CUTS=(5,10,20,40,75,120,150,195); ORD=(1,2); GRID=E.CAS["return_lambda_grid"](1e-3,1e6,180); R1=np.geomspace(2,200,25)
def blocks(L):
    return [np.arange(a,a+L) for a in range(200,361-L,L)]+[np.arange(a,a+L) for a in range(712,NT-L+1,L)]
n01=lambda x:(x-x.min())/(x.max()-x.min())
REG={}
for k,L in LC.items():
    F=L["flux"].copy()
    for i in range(NW):
        m=L["mask"][i]
        if m.any(): F[i,m]=pd.Series(np.where(m,np.nan,F[i])).rolling(15,center=True,min_periods=1).median().to_numpy()[m]
    REG[k]=F
def ridge(A0,X,y,e,grid):
    """A0 unpenalised, X penalised, weights 1/e; alpha by GCV on CASCADe's scaling (data over the mean of y/e)."""
    s=np.mean(y/e); w=1/e/s; A0w,Xw,yw=A0*w[:,None],X*w[:,None],y*w; Q,_=np.linalg.qr(A0w)
    Xp=Xw-Q@(Q.T@Xw); yp=yw-Q@(Q.T@yw); Us,D,Vt=np.linalg.svd(Xp,full_matrices=False); c=Us.T@yp; n=len(y); r0=yp@yp-c@c
    h=D**2/(D**2+grid[:,None]); rss=r0+(((1-h)*c)**2).sum(1); dof=A0.shape[1]+h.sum(1); g=n*rss/(n-dof)**2; a=grid[np.argmin(g)]
    b=Vt.T@(D/(D**2+a)*c); a0=np.linalg.lstsq(A0w,yw-Xw@b,rcond=None)[0]; return a0,b,a
def predict(ext,kind,cut,order,i,hold):
    L=LC[ext]; keep=np.arange(cut,NT); tn=n01(t[keep]); full=np.full(NT,np.nan); full[keep]=tn; pos=np.full(NT,np.nan); pos[keep]=n01(L["pos"][keep]); wid=np.full(NT,np.nan); wid[keep]=n01(L["width"][keep])
    y=L["flux"][i]; e=L["err"][i]; tr=keep[np.logical_not(np.isin(keep,hold))]; tr=tr[np.logical_not(L["mask"][i][tr])]
    if kind=="ramp":
        best=None
        for r in R1:
            A=np.column_stack([np.ones(NT),LCM[i]]+[full**o for o in range(1,order+1)]+[np.exp(-r*(t-t[cut]))]); c=np.linalg.lstsq(A[tr]/e[tr,None],y[tr]/e[tr],rcond=None)[0]; x=(((y-A@c)[tr]/e[tr])**2).sum()
            if best is None or x<best[0]: best=(x,A@c,c)
        return best[1][hold],best[2][1],0
    P=np.column_stack([pos]+[full**o for o in range(1,order+1)]+[wid])
    if kind=="off":
        A=np.column_stack([np.ones(NT),LCM[i],P]); c=np.linalg.lstsq(A[tr]/e[tr,None],y[tr]/e[tr],rcond=None)[0]; return A[hold]@c,c[1],0
    idx=np.flatnonzero(np.abs(np.arange(NW)-i)>=7); X=np.column_stack([P,REG[ext][idx].T]); mu,sd=X[tr].mean(0),X[tr].std(0); Xs=(X-mu)/sd
    A0=np.column_stack([np.ones(NT),LCM[i]]); a0,b,a=ridge(A0[tr],Xs[tr],y[tr],e[tr],GRID); return A0[hold]@a0+Xs[hold]@b,a0[1],a
def job(a):
    ext,kind,cut,order,Lb=a; B=blocks(Lb); L=LC[ext]; S=np.zeros((25,len(B))); C=S.copy()
    for i in range(25):
        sg=np.nanstd(np.diff(np.where(L["mask"][i],np.nan,L["flux"][i])[200:360]))/2**.5
        for j,h in enumerate(B):
            m=np.logical_not(L["mask"][i][h]); r=(L["flux"][i][h]-predict(ext,kind,cut,order,i,h)[0])[m]; S[i,j]=r.mean()**2/(sg**2/m.sum()); C[i,j]=(r**2).mean()/sg**2
    return a,S,C
if __name__=="__main__":
    k=np.arange(75,NT); L=LC["stdspec"]; r=E.cpm(t[k],L["flux"][:,k],L["err"][:,k],L["mask"][:,k],U,ORB,[n01(L["pos"][k]),-n01(t[k]),n01(L["width"][k])]); print("alpha here vs CASCADe routine",[ (round(float(np.log10(predict("stdspec","on",75,1,i,np.array([],int))[2])),2),round(float(np.log10(r["alpha"][i])),2)) for i in (1,8,20)],flush=True)
    J=[(x,k,c,o,b) for b in (40,80) for x in LC for k in ("on","off","ramp") for c in CUTS for o in ORD]
    with Pool(int(sys.argv[1])) as p: R=dict((a,(S,C)) for a,S,C in p.imap_unordered(job,J))
    np.save("predict.npy",R,allow_pickle=True)
