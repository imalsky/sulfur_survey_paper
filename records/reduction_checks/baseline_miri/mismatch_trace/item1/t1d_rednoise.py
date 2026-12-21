import csv, numpy as np
rows=list(csv.DictReader(open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1/t1_visits.csv')))
print("scatter of the 0.25 um bin depths around a straight line over 5-9.75 um (19 bins), against the bin errors; and the 10-10.5 / 10-11 contrasts with errors inflated by that factor")
for v in ['W39','H12','W80','H209','W107']:
    r=[x for x in rows if x['visit']==v and float(x['whi'])<=9.75+1e-9]
    w=np.array([(float(x['wlo'])+float(x['whi']))/2 for x in r]); d=np.array([float(x['depth_ppm']) for x in r]); e=np.array([float(x['err_ppm']) for x in r])
    A=np.vstack([np.ones_like(w),w-7.4]).T; c=np.linalg.lstsq(A/e[:,None],d/e,rcond=None)[0]; chi=(((d-A@c)/e)**2).sum(); dof=len(w)-2
    f=np.sqrt(chi/dof)
    # contrasts
    def agg(lo,hi):
        s=[x for x in rows if x['visit']==v and float(x['wlo'])>=lo-1e-9 and float(x['whi'])<=hi+1e-9]
        dd=np.array([float(x['depth_ppm']) for x in s]); ee=np.array([float(x['err_ppm']) for x in s]); ww=1/ee**2
        return (dd*ww).sum()/ww.sum(), ww.sum()**-.5
    a,ea=agg(9,10); b,eb=agg(10,10.5); g,eg=agg(10,11)
    print(f"{v:5s} chi2/dof around the line {chi/dof:5.2f} (factor {f:4.2f});  10-10.5 minus 9-10: {b-a:+6.0f} +- {np.hypot(ea,eb):4.0f} (x f: {np.hypot(ea,eb)*max(f,1):4.0f}) -> {(b-a)/(np.hypot(ea,eb)*max(f,1)):+5.1f} sigma;  10-11 minus 9-10: {g-a:+6.0f} +- {np.hypot(ea,eg):4.0f} (x f {np.hypot(ea,eg)*max(f,1):4.0f}) -> {(g-a)/(np.hypot(ea,eg)*max(f,1)):+5.1f} sigma")
