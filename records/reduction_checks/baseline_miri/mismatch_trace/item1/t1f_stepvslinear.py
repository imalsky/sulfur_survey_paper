import csv, numpy as np
rows=list(csv.DictReader(open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1/t1_visits.csv')))
print("0.25 um bins 8.5-12.0 um: chi2 (white-noise errors) of  constant | step at 10.0 | step at 10.5 | straight line | line+step(10.0)   [step = free offset of all bins redward]")
for v in ['W39','H12','W80','H209','W107']:
    r=[x for x in rows if x['visit']==v and 8.5<=float(x['wlo']) and float(x['whi'])<=12.0+1e-9]
    w=np.array([(float(x['wlo'])+float(x['whi']))/2 for x in r]); d=np.array([float(x['depth_ppm']) for x in r]); e=np.array([float(x['err_ppm']) for x in r])
    def chi(cols):
        A=np.vstack(cols).T; c=np.linalg.lstsq(A/e[:,None],d/e,rcond=None)[0]; return (((d-A@c)/e)**2).sum(), c
    one=np.ones_like(w); st10=(w>=10).astype(float); st105=(w>=10.5).astype(float); ln=w-10
    out=[chi([one])[0],chi([one,st10])[0],chi([one,st105])[0],chi([one,ln])[0],chi([one,ln,st10])[0]]
    c=chi([one,st10])[1]
    print(f"{v:5s} n={len(w)}  "+" | ".join(f"{x:6.1f}" for x in out)+f"   step10 = {c[1]:+.0f} ppm")
