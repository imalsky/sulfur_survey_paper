import numpy as np
R=np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hatp12b/predict.npy",allow_pickle=True).item()
g=lambda k,c,o,b:np.mean([R[(x,k,c,o,b)][0] for x in ("stdspec","optspec")],0).mean(0)
for b in (40,80):
    r=g("ramp",5,1,b)
    for k,c,o in (("on",120,1),("on",120,2),("off",120,1),("off",120,2)): d=g(k,c,o,b)-r; print(b,k,c,o,"minus production ramp (cut 5): %+.2f +- %.2f"%(d.mean(),d.std(ddof=1)/len(d)**.5),d.round(2))
