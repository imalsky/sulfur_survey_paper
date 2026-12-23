"""Per-pixel light curves: correlation of depth residuals with neighbours, and is the drift low-rank (pointing) or each pixel's own? usage: visit"""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *; from scipy.signal import savgol_filter
v=sys.argv[1]; L=load(v); fs=sorted(glob.glob(W+f"raw/{v}_seg*.npz")); r=np.concatenate([np.load(f)["ls"] for f in fs]).astype(float)
col=np.arange(4,68); bg=((col>=11)&(col<25))|((col>=48)&(col<60)); r=r-r[:,:,bg].mean(2)[:,:,None]; k=L["keep"]; t=L["t"][k]; f=r[k][:,:92,30:36]  # cols 34..39
f=f/np.median(f,0); s=1.4826*np.median(abs(np.diff(f,axis=0)),0)/2**.5; q=shape(L,6.9,t,np.median(L["prod"][:,0])*1e-6)[0]; q/=q.max(); D0=np.median(L["prod"][:,0])*1e-6
dt=np.median(np.diff(t))*1440; nb=int(round(7/dt)); n=len(t)//nb
# clip outliers
for j in range(6):
    m=pd.DataFrame(f[:,:,j]).rolling(21,center=True,min_periods=5).median().to_numpy(); f[:,:,j]=np.where(abs(f[:,:,j]-m)>5*s[:,j],m,f[:,:,j])
b=f[:n*nb].reshape(n,nb,92,6).mean(1); tb=t[:n*nb].reshape(n,nb).mean(1); qb=q[:n*nb].reshape(n,nb).mean(1); sb=s/np.sqrt(nb)
ts=tb-tb[0]; r1=30.
# remove what is common to a column (all rows): smooth in row
c=b/b.mean(1,keepdims=True)
c=c-savgol_filter(c,31,2,axis=1)
A=np.stack([np.ones(n),tb-tb.mean(),np.exp(-r1*ts),qb],1); X=np.linalg.pinv(A)@c.reshape(n,-1); dep=-X[3].reshape(92,6)*1e6; e=np.sqrt(np.linalg.inv(A.T@A)[3,3])*sb*1e6; res=(c.reshape(n,-1)-A@X).reshape(n,92,6)
print(v,"pixel depth residual: observed variance - white, sd ppm by column 34-39",np.sqrt(np.maximum(0,dep.var(0)-(e**2).mean(0))).round(0))
def cc(dr,dc,M=dep,w=e):
    a=M[:92-dr]; bb=M[dr:]; 
    if dc>0: a,bb=a[:,:-dc],bb[:,dc:]
    if dc<0: a,bb=a[:,-dc:],bb[:,:dc]
    return np.corrcoef(a.ravel(),bb.ravel())[0,1]
print("depth residual correlation with neighbour (drow,dcol):",{(a,b_):round(cc(a,b_),2) for a in range(4) for b_ in range(-2,3) if (a,b_)>(0,0)})
z=(res/sb)[:,:,1:5].reshape(n,-1); ev=np.linalg.svd(z,compute_uv=False)**2; rng=np.random.default_rng(0); w=rng.standard_normal(z.shape); w=w-A@(np.linalg.pinv(A)@w); ew=np.linalg.svd(w,compute_uv=False)**2
print("residual variance/white after line+ramp+transit",(z**2).sum()/(n-4)/z.shape[1],"\n top eigenvalue shares of the excess: ",((ev-ew)/np.sum(ev-ew))[:10].round(3))
# time scale of the excess: structure function of residual (var of difference at lag) / white
print("structure function of c (no fit) / white:",{f"{l*7} min":round(float(np.mean((c[l:]-c[:-l])**2/(2*sb**2))),2) for l in(1,2,4,8,16,32,48)})
# the same amplitude per column in ppm (excess)
print("excess rms (ppm) at lag 1.9 h by column",np.sqrt(np.maximum(0,np.mean((c[16:]-c[:-16])**2,(0,1))/2-(sb**2).mean(0))).__mul__(1e6).round(0))
np.savez(W+f"b12_{v}.npz",dep=dep,e=e,c=c,tb=tb,qb=qb,sb=sb)
