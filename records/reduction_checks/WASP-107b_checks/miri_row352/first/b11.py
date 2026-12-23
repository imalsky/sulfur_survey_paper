"""Per pixel (raw rates, side columns subtracted): noise, slow drift and transit depth of rows 346-358, columns 32-40; is (352,36) odd?"""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *
v=sys.argv[1]; L=load(v); fs=sorted(glob.glob(W+f"raw/{v}_seg*.npz")); r=np.concatenate([np.load(f)["ls"] for f in fs]).astype(float); r=r.reshape(len(r),93,64)
col=np.arange(4,68); bg=((col>=11)&(col<25))|((col>=48)&(col<60)); r=r-r[:,:,bg].mean(2)[:,:,None]; k=L["keep"]
wv=dict(zip(L["x"].astype(int),L["wave"])); np.set_printoptions(linewidth=200)
def stats(y):
    y=y/np.median(y); d=np.diff(y); s=1.4826*np.median(abs(d))/2**.5; return s*1e6
cols=range(32,41); rows=range(300,392)
Dp=np.full((93,9,2),np.nan); N=np.full((93,9),np.nan); A=np.full((93,9),np.nan)
for a in rows:
    for j,c in enumerate(cols):
        y=r[:,a-300,c-4]; o=fit(L,wv[a],y,full=True); Dp[a-300,j]=o[:2]; N[a-300,j]=stats(y[k]); q=o[2]["resid"]; nb=128 if v!="WASP-39b" else 50; m=len(q)//nb; A[a-300,j]=np.std(q[:m*nb].reshape(m,nb).mean(1))/(np.std(np.diff(q))/2**.5/np.sqrt(nb))
fl=np.median(r[k],0)[:,28:37]
print(v,"row | flux DN/group cols 32-40"); [print(a,fl[a-300].round(0).astype(int)," p2p ppm",N[a-300].round(0).astype(int)," red ratio",A[a-300].round(1)) for a in range(349,356)]
print("depths"); [print(a," ".join(f"{Dp[a-300,j,0]:6.0f}+-{Dp[a-300,j,1]:4.0f}" for j in range(9))) for a in range(346,359)]
exp=N[:, 4]*np.sqrt(fl[:,4]/np.median(fl[:,4])); ref=[x for x in range(92) if x!=52]
print(f"(352,36): p2p noise x sqrt(flux) {exp[52]:.0f} against other rows' col 36 {np.mean(exp[ref]):.0f} +- {np.std(exp[ref]):.0f}; red ratio {A[52,4]:.2f} against {np.median(A[ref,4]):.2f} (16-84 %: {np.percentile(A[ref,4],16):.2f}-{np.percentile(A[ref,4],84):.2f}); depth {Dp[52,4,0]:.0f} against col-36 median {np.median(Dp[ref,4,0]):.0f}, scatter {np.std(Dp[ref,4,0]):.0f}")
for j,c in enumerate(cols): print("col",c,"pixel depth scatter / error over rows 300-391: %.1f; sd %.0f ppm"%(np.std((Dp[:92,j,0]-np.median(Dp[:92,j,0]))/Dp[:92,j,1]),np.std(Dp[:92,j,0])))
np.savez(W+f"b11_{v}.npz",D=Dp,N=N,A=A,fl=fl)
