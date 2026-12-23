"""The published treatments applied to our data at the 6.8277-6.9710 um bin. usage: b16.py RATE_VARIANT"""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from px import *
var=sys.argv[1]; L=load("WASP-107b"); r,dq,r0=rates(var); E=L["edges"]; n=len(r)
q=P+"records/reduction_checks/miri_pass_bar_traces/wasp107b/"; d=pd.read_csv(q+"refs_dyrek_three.csv"); wz=pd.read_csv(q+"refs_welbanks.csv")
pub={k:(d[k+"_ppm"].values[2:36],d[k+"_err_ppm"].values[2:36]) for k in("eureka","cascade","teatro")}; a=np.full(34,np.nan),np.full(34,np.nan); a[0][1:]=wz.depth_ppm.values[:33]; a[1][1:]=wz.err_ppm.values[:33]; pub["welbanks"]=a
def trim(k): m=np.zeros(n,bool); m[k:]=True; return m
C7=np.r_[12:20,52:60]; o7=np.r_[18:25,48:55]
ORB=dict(t0=59963.9687968,per=5.7214742,a=18.10815,inc=89.59059,ecc=0.,w=90.); WO=dict(t0=59958.247242129+5.72148722,per=5.72148722,a=18.0328,inc=89.564,ecc=.054,w=-1.92)
ex=[pd.Series(L["d"][k].values).interpolate().bfill().ffill().to_numpy() for k in("centroid_y","centroid_sy")]; ex=[(x-np.median(x)) for x in ex]
rec={ # name: (rowflux kwargs, rows dropped, fit kwargs, compared column)
 "ours (352 out)":(dict(method="optimal"),(352,),{},None), "ours, row 352 in, flagged pixel dropped":(dict(method="optimal"),(),{},None),
 "ours, row 352 in, flagged pixel used":(dict(method="optimal",flagged="use"),(),{},None), "ours, row 352 in, pixel interpolated":(dict(method="optimal",flagged="interp"),(),{},None),
 "CASCADe: median bg 12-19+52-59, 8 px box, pixel interpolated":(dict(bg="median",bgcols=C7,ap=(32,39),flagged="interp"),(),dict(keep=trim(744)),"cascade"),
 "CASCADe, but 352 out":(dict(bg="median",bgcols=C7,ap=(32,39),flagged="interp"),(352,),dict(keep=trim(744)),"cascade"),
 "TEATRO: 12 px box, pixel interpolated, trim 1.4 h, line only":(dict(ap=(30,41),flagged="interp"),(),dict(keep=trim(773),ramp=False),"teatro"),
 "TEATRO, but 352 out":(dict(ap=(30,41),flagged="interp"),(352,),dict(keep=trim(773),ramp=False),"teatro"),
 "Dyrek Eureka!: median bg 7+7, hw 4 optimal, pixel interpolated, quadratic+ramp":(dict(bg="median",bgcols=o7,ap=(32,40),flagged="interp",method="optimal"),(),dict(poly=2,orb=ORB),"eureka"),
 "Dyrek Eureka!, pixel dropped":(dict(bg="median",bgcols=o7,ap=(32,40),flagged="drop",method="optimal"),(),dict(poly=2,orb=ORB),"eureka"),
 "Dyrek Eureka!, but 352 out":(dict(bg="median",bgcols=o7,ap=(32,40),flagged="interp",method="optimal"),(352,),dict(poly=2,orb=ORB),"eureka"),
 "Welbanks: hw 4 optimal, 352 out, trim 800, x and width":(dict(ap=(32,40),method="optimal"),(352,288),dict(keep=trim(800),extra=ex,orb=WO,r1grid=np.geomspace(15,100,15)),"welbanks"),
 "Welbanks, but 352 in":(dict(ap=(32,40),method="optimal"),(288,),dict(keep=trim(800),extra=ex,orb=WO,r1grid=np.geomspace(15,100,15)),"welbanks")}
print("RATES",var,r.shape); out={}
for nm,(rk,dr,fk,cmp_) in rec.items():
    f,R=rowflux(r,dq,r0,L,**rk); z=bins(L,f,R,dr,**fk); out[nm]=z; s=f"{nm:80s} {z[13,0]:6.0f}+-{z[13,1]:3.0f} |"
    for k in ([cmp_] if cmp_ else pub):
        D,e=pub[k]; g=np.isfinite(D)&np.isfinite(z[:,0]); g[13]=False; sg=np.hypot(z[:,1],e); of=np.sum(((z[:,0]-D)/sg**2)[g])/np.sum((1/sg**2)[g]); x=(z[:,0]-D-of)/sg; s+=f" {k} {z[13,0]-D[13]-of:+4.0f} ppm {x[13]:+.2f}s (others rms {np.std((z[:,0]-D-of)[g]):.0f})"
    print(s,flush=True)
if var=="prod" and True:
    f,R=rowflux(r,dq,r0,L,method="optimal"); i=[int(np.flatnonzero(L["x"]==k)[0]) for k in R if k<392]; k=L["keep"]; print("check: copy/production optimal row flux, scatter of ratio relative to noise: %.3f"%np.median([np.std((f[k,j]/L["opt"][k,ii])/np.median(f[k,j]/L["opt"][k,ii]))/np.std(np.diff(L["opt"][k,ii]))*2**.5*np.median(L["opt"][k,ii]) for j,ii in enumerate(i)]))
np.savez(W+f"b16_{var}.npz",**{str(i):v for i,v in enumerate(out.values())},names=list(out))
