from astroquery.mast import Observations; Observations.TIMEOUT=300; import numpy as np, os, json
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/blank/"
t=Observations.query_criteria(obs_collection="JWST",instrument_name="MIRI/SLITLESS",filters="P750L")
def f(x):
    try: return float(x)
    except Exception: return np.nan
out=[]
for r in t:
    n=str(r["target_name"]).upper(); i=str(r["obs_id"]); bk=(("BKG" in n or "BACK" in n or n.endswith("-BG")) and "WBKG" not in n) or i.startswith("jw02783002001_03103")
    if not bk or not i.endswith("mirimage") or str(r["dataRights"])!="PUBLIC": continue
    # nearest star observation of the same programme
    st=[(f(q["t_min"])-f(r["t_min"]),str(q["target_name"])) for q in t if str(q["proposal_id"])==str(r["proposal_id"]) and str(q["obs_id"])!=i and not any(k in str(q["target_name"]).upper().replace("WBKG","") for k in ("BKG","BACK","-BG"))]
    st=sorted([s for s in st if abs(s[0])<2],key=lambda s:abs(s[0]))[:1]; fn=i+"_rateints.fits"; p=B+fn
    if not os.path.exists(p):
        s=Observations.download_file("mast:JWST/product/"+fn,local_path=p)
        if s[0]!="COMPLETE": print("FAIL",fn,s); continue
    out.append(dict(file=fn,target=n,t=f(r["t_min"]),exp=f(r["t_exptime"]),star=st)); print(fn,n,"%.0f s"%f(r["t_exptime"]),os.path.getsize(p)>>10,"kB | nearest star obs start minus this start (d):",st,flush=True)
json.dump(out,open(B+"list.json","w"))
