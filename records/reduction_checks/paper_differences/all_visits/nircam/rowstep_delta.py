"""Per-bin depth change between the old and new Stage 4 pub light curves at one fixed (old) orbit: the Stage 3 change
(NIRCam row-by-row subtraction, revision 1 -> 2). Prints block means over wavelength; writes out/delta_<visit>.csv."""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C
VIS=["WASP-80b_F322W2","WASP-80b_F444W","GJ3470b_F322W2","GJ3470b_F444W","WASP-107b_F322W2","WASP-107b_F444W","HD209458b_F322W2","HD209458b_F444W","WASP-39b_F322W2"]
for t in VIS:
    s=C.load_settings(t,"nrcalong"); top=L.topdir(t); otop=L.old_topdir(t)
    lcn,lco=L.load(top),L.load(otop); oro=L.orbit_of(L.old_orbit_record(t)); per=s["period"]
    kn=L.driver_kept(s,top,lcn["t"]); ko=L.driver_kept(s,otop,lco["t"])
    fn=L.fit_all(s,lcn,oro,per,kept=kn.copy()); fo=L.fit_all(s,lco,oro,per,kept=ko.copy())
    dn=fn.rp**2*1e6; do=fo.rp**2*1e6; w=0.5*(fn.wave_low+fn.wave_hig)
    inb=L.C.in_fit_band(s["fit_band_um"],fn.wave_low.to_numpy(),fn.wave_hig.to_numpy())
    d=(dn-do)[inb]; w=w[inb].to_numpy(); e=(fn.err_lo*2*fn.rp*1e6)[inb].to_numpy()
    pd.DataFrame(dict(wave=w,delta=d,err=e,depth_old=do[inb].to_numpy(),depth_new=dn[inb].to_numpy())).to_csv(f"out/delta_{t}.csv",index=False)
    x=w-w.mean(); sl=np.polyfit(x,d,1)[0]
    nb=4; edges=np.quantile(w,np.linspace(0,1,nb+1)); blocks=[d[(w>=edges[i])&(w<=edges[i+1])].mean() for i in range(nb)]
    print(f"{t:18s} mean {d.mean():+7.1f} median {np.median(d):+7.1f} rms-about-mean {d.std():5.1f} slope {sl:+7.1f} ppm/um  quarter means {[round(b,1) for b in blocks]}  median err {np.median(e):.0f}",flush=True)
