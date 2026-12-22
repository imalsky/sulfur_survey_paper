import numpy as np
R=np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hatp12b/predict.npy",allow_pickle=True).item(); CUTS=(5,10,20,40,75,120,150,195)
for b in (40,80):
    for q,nm in ((0,"block-mean chi2"),(1,"per-point chi2")):
        print("\n##",nm,"blocks of",b); print("%-14s"%"cell"+"".join("%7d"%c for c in CUTS))
        for k in ("on","off","ramp"):
            for o in (1,2):
                for x in ("stdspec","optspec"): print("%-14s"%f"{k} o{o} {x[:3]}"+"".join("%7.2f"%R[(x,k,c,o,b)][q].mean() for c in CUTS))
        for k in ("on","off","ramp"):
            T={(c,o):np.mean([R[(x,k,c,o,b)][q] for x in ("stdspec","optspec")],0).mean(0) for c in CUTS for o in (1,2)}; best=min(T,key=lambda z:T[z].mean())
            print("  %s pooled best cut,order %s score %.3f; paired difference (block SE):"%(k,best,T[best].mean())," ".join("%s:+%.2f(%.2f)"%(z,(T[z]-T[best]).mean(),(T[z]-T[best]).std(ddof=1)/len(T[best])**.5) for z in sorted(T,key=lambda z:T[z].mean())[1:9]))
