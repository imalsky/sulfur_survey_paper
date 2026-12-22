"""Which set carries the order 2 slope, and where in time: slope-projected difference light curves of every pair of box-like sets."""
exec(open("ord2.py").read().split('if __name__=="__main__":')[0])
from astropy.io import fits
seg=[]
import glob
for f in sorted(glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/**/*nis_uncal.fits",recursive=True))[:6]: h=fits.getheader(f); seg.append((f.split("/")[-1][-25:],h.get("INTSTART"),h.get("INTEND")))
print("segments",seg); T=des["lin"][12][0][:,0]; P={}
def proj(A,B,sch="R100"):
    K,Hs,DY,SD,_=compare(A,B,"lin",sch); wt=wr[K]; xm=(wt*x[K]).sum()/wt.sum(); s=wt*(x[K]-xm)/(wt*(x[K]-xm)**2).sum(); return s@DY*1e6,K,DY
ED=[0,60,120,180,217,240,270,300,330,360,385,410,450,490,537]
for a,b in (("ours","box"),("ours","atoca"),("atoca","box"),("ours_owntrace","box"),("ours","ours_owntrace"),("ours_nofill","box")):
    y,K,DY=proj(a,b); P[a+"-"+b]=y; sd=1.4826*np.median(abs(np.diff(y)))/2**.5
    print("%-22s"%(a+"-"+b),[int(y[i:j].mean()) for i,j in zip(ED[:-1],ED[1:])],"err of a 40 block",int(sd/40**.5))
    # best single step in time with transit in the model
    J=np.column_stack([np.ones(nt),tm,T]); r0=((y-J@np.linalg.lstsq(J,y,rcond=None)[0])**2).sum(); best=[]
    for k in range(20,517,1): A=np.column_stack([J,np.arange(nt)>=k]); c=np.linalg.lstsq(A,y,rcond=None)[0]; best.append((((y-A@c)**2).sum(),k,c[-1],-c[2]))
    q=min(best); c0=np.linalg.lstsq(J,y,rcond=None)[0]; print("    transit part %.0f; best step at integration %d: step %.0f, transit part then %.0f, chi2 gain %.1f"%(c0[2],q[1],q[2],-q[3],(r0-q[0])/sd**2))
np.savez("ord2_proj.npz",**P)
# bin values of depth difference
idx=X.blocks(nt,20,800,np.random.default_rng(4))
for a,b in (("ours","box"),("ours","atoca"),("atoca","box")):
    q=score(a,b,"lin","R100",idx); print(a,b,[(round(float(i),3),int(j),int(k)) for i,j,k in zip(x,q[4],q[5].std(0))])
# flux ratio by wavelength, out of transit
oot=np.r_[0:180,410:nt]; f={k:np.nanmedian(D[k][1][oot],0) for k in ("ours","box","atoca","ours_owntrace")}; w=D["box"][0]
for k in ("ours","atoca","ours_owntrace"): r=f[k]/f["box"]; print("flux",k,"/ box",[(round(a,2),round(float(100*np.nanmedian(r[(w>=a)&(w<a+.03)])),2)) for a in np.arange(.6,.86,.03)])
