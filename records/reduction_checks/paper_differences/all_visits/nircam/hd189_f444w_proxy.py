"""HD 189733b F444W (ramp visit, sampled in production): least squares with the ramp 1 + r0 exp(-r1 t), r1 held at the white-light value,
as a PROXY. Calibrate: proxy new LC/new orbit vs production offset. Then 2x2 (LC new/old x orbit new/old) and Zhang's orbit."""
import sys, json, numpy as np, pandas as pd, batman
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C
from scipy.optimize import least_squares
V="HD189733b_F444W"; s=C.load_settings(V,"nrcalong"); top=L.topdir(V); otop=L.old_topdir(V); per=s["period"]
print("old topdir",otop)
lcn,lco=L.load(top),L.load(otop)
orn_rec=json.load(open(f"{top}/orbit.json")); oro_rec=L.old_orbit_record(V)
orn,oro=L.orbit_of(orn_rec),L.orbit_of(oro_rec)
r1n=orn_rec["detectors"]["nrcalong"]["baseline"]["r1"]; r1o=oro_rec["detectors"]["nrcalong"]["baseline"]["r1"]
ZH={"t0":orn["t0"],"a":8.884,"inc":float(np.degrees(np.arccos(0.6665/8.884)))}
kn=L.driver_kept(s,top,lcn["t"]); ko=L.driver_kept(s,otop,lco["t"])
def fit(lc,kept,orb,r1,u=None):
    rows=[]
    for ch in range(len(lc["flux"])):
        good=kept&np.logical_not(lc["mask"][ch])&np.isfinite(lc["flux"][ch])&np.isfinite(lc["err"][ch])&(lc["err"][ch]>0)
        t=lc["t"][good]; sc=np.median(lc["flux"][ch][good]); f=lc["flux"][ch][good]/sc; e=lc["err"][ch][good]/sc
        q=batman.TransitParams(); q.t0,q.per,q.a,q.inc,q.ecc,q.w=orb["t0"],per,orb["a"],orb["inc"],0.,90.
        q.rp,q.limb_dark,q.u=0.15,"quadratic",[float(x) for x in (lc["ld"][ch] if u is None else u[ch])]
        m=batman.TransitModel(q,t); x=t-t.mean(); tr=t-t[0]
        def res(p): q.rp=p[0]; return (m.light_curve(q)*(p[1]+p[2]*x)*(1+p[3]*np.exp(-r1*tr))-f)/e
        sol=least_squares(res,[0.15,1,0,3e-4],x_scale="jac",xtol=1e-12,ftol=1e-12,gtol=1e-12)
        scat=np.sqrt(2*sol.cost/(len(t)-4)); err=scat*np.sqrt(np.linalg.inv(sol.jac.T@sol.jac)[0,0])
        rows.append(dict(ch=ch,rp=sol.x[0],err_lo=err,err_hi=err,scatter_mult=scat))
    return pd.DataFrame(rows).assign(wave_low=lc["edges"][:,0],wave_hig=lc["edges"][:,1])
out={}
for name,lc,k,orb,r1 in (("NN",lcn,kn,orn,r1n),("NO",lcn,kn,oro,r1n),("OO",lco,ko,oro,r1o),("ON",lco,ko,orn,r1o),("N_Zhang_orbit",lcn,kn,ZH,r1n),("NN_r1old",lcn,kn,orn,r1o)):
    g=L.bar(fit(lc,k,orb,r1),s); out[name]=g["offset_ppm"]
    print(name,"offset %.1f slope %.1f (%.2f sig) med %.2f ratio %.2f"%(g["offset_ppm"],g["slope_ppm_per_um"],g["slope_over_scaled_err"],g["median_abs_resid_sigma"],g["median_error_ratio_ours_over_published"]),flush=True)
json.dump(out,open("out/hd189_f444w_proxy.json","w"))
print("production (compare.json) new offset",json.load(open(f"{top}/compare.json"))["groups"]["nrcalong"]["offset_ppm"],"old (git) -43.2")
