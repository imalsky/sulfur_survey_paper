"""Pointing keywords of every survey visit from the public MAST JWST keyword search (program and observation numbers only)."""
import sys, json, tomllib, time, urllib.parse, urllib.request
O=sys.argv[1]
t=tomllib.load(open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline/targets.toml","rb"))
SVC={"SOSS":"Nis","G395H":"Nrs","G395M":"Nrs","F322W2":"Nrc","F444W":"Nrc","MIRI_LRS":"Mir"}
def q(svc,filt,cols="*"):
    r={"service":svc,"params":{"columns":cols,"filters":filt},"format":"json","pagesize":5000,"page":1}
    d=("request="+urllib.parse.quote(json.dumps(r))).encode()
    x=urllib.request.Request("https://mast.stsci.edu/api/v0/invoke",data=d,headers={"Content-type":"application/x-www-form-urlencoded","User-Agent":"Mozilla/5.0"})
    return json.loads(urllib.request.urlopen(x,timeout=90).read())
out={}
NAME={"Nis":"Mast.Jwst.Filtered.Niriss","Nrs":"Mast.Jwst.Filtered.Nirspec","Nrc":"Mast.Jwst.Filtered.Nircam","Mir":"Mast.Jwst.Filtered.Miri"}
for v,s in t.items():
    if v in("defaults","excluded"): continue
    mode=s.get("mode","G395H"); 
    try:
        r=q(NAME[SVC[mode]],[{"paramName":"program","values":[str(int(s["program"]))]},{"paramName":"observtn","values":[str(s["obs"])]}])
        d=[x for x in r.get("data",[]) if x.get("productLevel") in ("1b","2b","2a","1B") or True]
        out[v]={"mode":mode,"program":s["program"],"obs":s["obs"],"rows":d}
        k={}
        for x in d: k.setdefault((x.get("exp_type"),x.get("subarray"),x.get("filter"),x.get("pupil"),x.get("apername")),x)
        print(v,mode,s["program"],s["obs"],len(d))
        for a,x in k.items(): print("    ",a,{z:x.get(z) for z in("gs_v3_pa","pa_v3","pa_aper","roll_ref","pwcpos","date_obs","expstart","targ_ra","targ_dec","ra_ref","dec_ref")})
    except Exception as e: print(v,"ERR",repr(e)[:200])
    time.sleep(.5)
json.dump(out,open(O+"/mast.json","w"))
