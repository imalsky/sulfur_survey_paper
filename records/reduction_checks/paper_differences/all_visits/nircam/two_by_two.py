"""2x2: Stage 1-3 products (new, old) x orbit (new, old). Offsets by the pass bar. Usage: two_by_two.py VISIT"""
import sys, json, numpy as np
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C
t=sys.argv[1]
s=C.load_settings(t,"nrcalong"); top=L.topdir(t); otop=L.old_topdir(t)
assert not L.R.needs_sampler(s)
lcn, lco = L.load(top), L.load(otop)
orn = L.orbit_of(json.load(open(f"{top}/orbit.json"))); oro = L.orbit_of(L.old_orbit_record(t))
per=s["period"]
kn = L.driver_kept(s, top, lcn["t"]); ko = L.driver_kept(s, otop, lco["t"])
print(t, "kept new/old", kn.sum(), ko.sum(), "orbit new", orn, "old", oro)
out={}
for name,lc,k,orb in (("NN",lcn,kn,orn),("NO",lcn,kn,oro),("OO",lco,ko,oro),("ON",lco,ko,orn)):
    f=L.fit_all(s,lc,orb,per,kept=k.copy()); g=L.bar(f,s)
    out[name]=dict(off=g["offset_ppm"],slope=g["slope_ppm_per_um"],ratio=g["median_error_ratio_ours_over_published"],med=g["median_abs_resid_sigma"],sl_sig=g["slope_over_scaled_err"])
    print(name, {k:round(v,2) for k,v in out[name].items()}, flush=True)
for nm,fn in (("compare_new",top),("compare_old",None)):
    pass
json.dump(out,open(f"out/2x2_{t}.json","w"),indent=1)
