"""Current (rerun) Stage 4 pub light curves refit with the paper's orbit, limb darkening, trim, trend terms and spot model,
one factor at a time, on top of OUR CURRENT orbit (orbit.json of the full rerun). Reuses the refit libraries of the earlier
slope traces in records/reduction_checks/*/ (imported, not modified). Usage: paper_cases.py VISIT"""
import sys, importlib.util, json, numpy as np, pandas as pd
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C
R="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks"
V=sys.argv[1]
DIR={"WASP-80b_F322W2":"WASP-80b_checks/f322w2_slope","WASP-80b_F444W":"WASP-80b_checks/f444w_slope",
     "GJ3470b_F322W2":"GJ3470b_checks/f322w2_slope","GJ3470b_F444W":"GJ3470b_checks/f444w_slope","WASP-107b_F322W2":"WASP-107b_checks/f322w2_slope"}[V]
sys.path.insert(0,f"{R}/{DIR}")
spec=importlib.util.spec_from_file_location("rc",f"{R}/{DIR}/run_cases.py"); rc=importlib.util.module_from_spec(spec); spec.loader.exec_module(rc)
F=rc.F
s=C.load_settings(V,"nrcalong"); top=L.topdir(V)
orn=L.orbit_of(json.load(open(f"{top}/orbit.json")))
NEW=dict(F.OURS_ORBIT); NEW.update(t0=orn["t0"],a=orn["a"],inc=orn["inc"])
print(V,"hardcoded old ours orbit",F.OURS_ORBIT,"\n new",NEW)
sel={"WASP-80b_F322W2":["base","ld_theirs","orbit_epf","trim_theirs","sys_ypos_ywidth","all_theirs","all_theirs_but_ld","all_theirs_ld_free","all_theirs_q1_free_our_q2","ld_theirs_orbit_epf","quad_trend"],
 "WASP-80b_F444W":["base","ld_theirs","orbit_epf","trim_theirs","spot_fleck","sys_ypos_ywidth","all_theirs","all_theirs_but_ld","all_theirs_but_spot","all_theirs_ld_free"],
 "GJ3470b_F322W2":["base","ld_theirs","orbit_table2","orbit_epf","trim_theirs_150","sys_ypos_ywidth","pegasus_all","pegasus_but_ld","eureka_all","eureka_but_ld","quad"],
 "GJ3470b_F444W":["base","ld_theirs","orbit_table2","orbit_epf","trim_theirs_150","sys_ypos_ywidth","pegasus_all","pegasus_but_ld","eureka_all","eureka_but_ld","quad"],
 "WASP-107b_F322W2":["base","ld_theirs","orbit_theirs","sys_ypos_ywidth","sys_quad","eureka_all","eureka_all_quad","eureka_but_ld","eureka_ld_free"]}[V]
if len(sys.argv)>2: sel=sys.argv[2:]
def one_case(name):
    c=dict(rc.CASES[name])
    if c.get("orbit") is None or c.get("orbit") is F.OURS_ORBIT: c["orbit"]=NEW
    rc.CASES["_tmp_"+name]=c
    rows=[rc.one(("_tmp_"+name,ch)) for ch in range(rc.NCH)]
    df=pd.DataFrame(rows)
    f=pd.DataFrame(dict(rp=df.rp,err_lo=df.rp_err,err_hi=df.rp_err,scatter_mult=1.0,wave_low=rc.LC["wave_low"],wave_hig=rc.LC["wave_hi"]))
    g=L.bar(f,s); return g,df
out=[]
base=None
for name in sel:
    g,df=one_case(name)
    row=dict(case=name,offset=g["offset_ppm"],slope=g["slope_ppm_per_um"],slope_sig=g["slope_over_scaled_err"],med=g["median_abs_resid_sigma"],ratio=g["median_error_ratio_ours_over_published"])
    out.append(row); print({k:(round(v,2) if not isinstance(v,str) else v) for k,v in row.items()},flush=True)
    df.assign(d=df.rp**2*1e6).to_csv(f"out/paper_{V}_{name}.csv",index=False)
pd.DataFrame(out).to_csv(f"out/paper_cases_{V}{"_extra" if len(sys.argv)>2 else ""}.csv",index=False)
