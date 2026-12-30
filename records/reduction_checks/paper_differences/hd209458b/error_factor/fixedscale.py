import json,csv,numpy as np
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; W=P+"scratch/xue_errors/logs/"
T=np.array([[float(x) for x in r] for r in list(csv.reader(open(P+"records/published_spectra/raw/zenodo_10557924/spectra_final.csv")))[2:]]); T={"322":T[:37],"444":T[44:]}
for f in T:
    K={}
    for l in open(W+f"all{f}.jsonl"):
        x=json.loads(l)
        if x["v"]=="K": K[x["ch"]]=x
    e,s=(np.array([K[i][k] for i in sorted(K)]) for k in ("e","sm")); X=T[f][:,3]*1e4
    print(f,"sd ln(Xue/K)",np.std(np.log(X/e)).round(3),"| sd ln(Xue/(K without the scatter multiplier))",np.std(np.log(X*s/e)).round(3),"| multiplier needed if none was fitted",np.median(X*s/e).round(2))
