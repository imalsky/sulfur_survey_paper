"""Rows 348-356 and the bin: fit error, residual-permutation error (production spectra), and what each pixel of rows 350, 351 adds (raw)."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *; from scipy.signal import savgol_filter
L=load("WASP-107b"); x=L["x"]; w=dict(zip(x.astype(int),L["wave"])); ix={int(a):i for i,a in enumerate(x)}
def S(rr): return np.where(L["optmask"],np.nan,L["opt"])[:,[ix[r] for r in rr]].sum(1)
def bead(rr,n=200):
    f=S(rr); wv=np.mean([w[r] for r in rr]); d=fit(L,wv,f,full=True); g=d[2]["g"]; res=d[2]["resid"]; f0=f.copy(); f0[g]=f[g]*np.exp(-res); o=[]
    for s in np.linspace(0,len(res),n,endpoint=False).astype(int)[1:]:
        for sg in (1,-1):
            y=f0.copy(); y[g]=f0[g]*np.exp((np.roll(res,s) if sg>0 else np.roll(res[::-1],s))); o.append(fit(L,wv,y,good=g,r1grid=np.array([d[2]["r1"]]))[0])
    return d[0],d[1],np.std(o),d[2]["r1"]
for rr in [[r] for r in range(348,357)]+[[350,351],[350,351,352],[353,354,355,356],[346,347,348,349]]: z=bead(rr); print(rr,"%.0f, fit error %.0f, residual permutation %.0f = %.2f x (ramp rate %.0f/day)"%(z[0],z[1],z[2],z[2]/z[1],z[3]))
z=np.load(W+"b11_WASP-107b.npz"); D=z["D"][:92,:,0]; F=z["fl"][:92]; sm=np.array([savgol_filter(D[:,j],31,1) for j in range(9)]).T; fr=F/F.sum(1,keepdims=True)
for r in (350,351,352,353): c=fr[r-300]*(D[r-300]-sm[r-300]); print(r,"pixel contributions to the row's depth departure (ppm), cols 32-40:",c.round(0).astype(int),"sum",int(c.sum()))
c=fr*(D-sm); print("typical size of a contribution, sd over rows:",c.std(0).round(0).astype(int),"; sum",int(c.sum(1).std()))
