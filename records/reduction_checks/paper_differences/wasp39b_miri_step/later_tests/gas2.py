"""SO in detail: abundance against SO2, second absorbers on top, and the same test on the three published reductions and on two halves of the data."""
src=open("gas.py").read().split("one=np.ones")[0]; exec(src)
import csv
from scipy.optimize import minimize
one=np.ones(len(x)); b9=(x>9)&(x<10); b10=(x>10)&(x<11)
Hf=390.
def fit(d,Ci,M,ks,ok=None):
    ok=np.ones(len(d),bool) if ok is None else ok; Ci=np.linalg.inv(np.linalg.inv(Ci)[np.ix_(ok,ok)]); on=one[ok]
    def y(p): e=np.exp(M/Hf-M.max()/Hf)*1.; 
    def mod(p): s=np.exp((M-M.max())/Hf); 
    def full(p):
        s=np.exp((M-M.max())/Hf)
        for a,k in zip(p,ks): s=s+np.exp(np.clip(a,-30,12))*k/k.max()
        return Hf*np.log(s)+M.max()
    def c(p): r=(d-full(p))[ok]; o=(on@Ci@r)/(on@Ci@on); r=r-o; return r@Ci@r
    best=None
    for s0 in np.ndindex(*(4,)*len(ks)):
        q=minimize(c,np.array(s0)*1.5-3.5,method="Nelder-Mead",options=dict(maxiter=600)) if ks else None
        if q is None: best=(c([]),[]); break
        if best is None or q.fun<best[0]: best=(q.fun,q.x)
    r=d-full(best[1]); o=(on@Ci@r[ok])/(on@Ci@on); r=r-o; return best[0],best[1],r[b10&ok].mean()-r[b9&ok].mean(),o,r
kS=T["SO"]; c0,_,s0,_,_=fit(d,Ci,m,[]); c1,p1,s1,o1,r1=fit(d,Ci,m,[kS]); print("base chi2 %.1f, residual fall %+.0f | with SO chi2 %.1f, residual fall %+.0f"%(c0,s0,c1,s1))
# abundance ratio: SO2 amount inside the model from the no-SO2 column
k2=T["SO2"]; b=(x>7)&(x<8); a2=np.median(((np.exp(m/Hf)-np.exp(mn/Hf))/k2)[b])/np.exp(m.max()/Hf); print("SO/SO2 abundance ratio needed %.1f (1 mbar, 1000 K cross sections)"%(np.exp(p1[0])/kS.max()/a2))
# uncertainty of the SO amount and of the fall by refitting bootstrap draws
R=[]; rng=np.random.default_rng(1); bt=z["bt"]
for j in rng.integers(0,len(bt),40): q=fit(d+bt[j],Ci,m,[kS]); R.append((q[2],np.exp(q[1][0])/kS.max()/a2))
R=np.array(R); print("bootstrap: residual fall with SO %+.0f +- %.0f; SO/SO2 16-84 %%: %.1f - %.1f"%(R[:,0].mean(),R[:,0].std(),*np.percentile(R[:,1],[16,84])))
print("second absorber on top of SO"); O=[]
for n in T:
    if n!="SO" and T[n].max()>0: q=fit(d,Ci,m,[kS,T[n]]); O.append((q[0]-c1,n,q[2]))
[print("   %-32s chi2 change %.1f residual fall %+.0f"%(n,c,f)) for c,n,f in sorted(O)[:8]]
print("\npublished reductions (their errors, our bins by interpolation of the model)")
for i in (1,2,3):
    f=P+f"sulfur_survey_paper/records/published_spectra/raw/WASP-39b/WASP_39_b_3.11466_5352_{i}.tbl"; L=[l for l in open(f)]; h=[l for l in L if l.startswith("|")][0]; print(i,h.strip()[:200]) if i==1 else None
import h5py
Z=P+"sulfur_survey_paper/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/Figure2_Spectra/spectra/"
for f in sorted(glob.glob(Z+"*.h5")):
    with h5py.File(f) as h: K={k:np.array(h[k]).astype(float) for k in h if np.issubdtype(h[k].dtype,np.number)}
    xx=K["wavelength"]; dd=K["dppm"]; ek=[k for k in K if "err" in k.lower() and "wave" not in k.lower()]; e=np.mean([abs(K[k]) for k in ek],0); 
    if dd.max()<1: dd,e=dd*1e6,e*1e6
    ip=lambda v:np.interp(xx,x,v); s=globals(); b9,b10=(xx>9)&(xx<10),(xx>10)&(xx<11); one=np.ones(len(xx)); C_=np.diag(1/e**2); q0=fit(dd,C_,ip(m),[]); q1=fit(dd,C_,ip(m),[ip(kS)]); print("%-34s n %d err keys %s | chi2 %.1f fall %+.0f | with SO chi2 %.1f fall %+.0f +- %.0f"%(f.split("/")[-1],len(xx),ek,q0[0],q0[2],q1[0],q1[2],np.hypot(e[b9].mean()/b9.sum()**.5,e[b10].mean()/b10.sum()**.5)))
