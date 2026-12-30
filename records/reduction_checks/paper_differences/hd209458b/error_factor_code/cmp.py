import json,csv,numpy as np,pandas as pd
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
A=P+"records/reduction_checks/paper_differences/hd209458b/error_factor/results/"
q=pd.DataFrame([json.loads(l) for l in open("old.jsonl")])
for flt,key in(("444","444xue"),("322","322ctrl")):
    k=pd.DataFrame([json.loads(l) for l in open(A+f"all{flt}.jsonl")]); 
    if flt=="444": print(k.key.unique(),k.v.unique())
    r=pd.read_csv(P+f"records/published_spectra/pass_bar_references/HD209458b/F{'444W' if flt=='444' else '322W2'}_Xue.csv",comment="#"); 
    if flt=="444": print(r.head(2).to_string())
    k=k[k.v=="K"]
    for (nl,tol),g in q[q.flt==flt].groupby(["nlive","tol"]):
        g=g.sort_values("ch"); m=k.groupby("key").apply(lambda z:z.set_index("ch").e)
        for kk in k.key.unique():
            e=k[k.key==kk].set_index("ch").e.reindex(g.ch).to_numpy(); print(flt,nl,tol,kk,"n",len(g),"old/K",np.round(g.e.to_numpy()/e,2),"med",round(np.nanmedian(g.e.to_numpy()/e),3))
