import json,glob,sys,numpy as np
for p in sys.argv[2:]:
    o=[json.load(open(f)) for f in sorted(glob.glob(f"{sys.argv[1]}/{p}_*.json"))]
    r=o[0]["real"]; print(p,np.round(o[0]["contacts"],1),"fakes",sum(len(x["fake"]["none"]) for x in o))
    for k in r:
        f=np.array([y for x in o for y in x["fake"][k]])
        print(f"  {k:26s}", " | ".join(f"{l} real {r[k][j]:6.1f} fakes 50/95% {np.percentile(f[:,j],50):5.1f} {np.percentile(f[:,j],95):5.1f} P {np.mean(f[:,j]>=r[k][j]):.2f}" for j,l in enumerate(("fixed","free"))))
