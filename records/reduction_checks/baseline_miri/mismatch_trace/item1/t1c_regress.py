import numpy as np, csv
rows=list(csv.DictReader(open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1/t1_visits.csv')))
vis=['W39','H12','W80','H209','W107']
def agg(v,lo,hi):
    r=[x for x in rows if x['visit']==v and float(x['wlo'])>=lo-1e-9 and float(x['whi'])<=hi+1e-9]
    d=np.array([float(x['depth_ppm']) for x in r]); e=np.array([float(x['err_ppm']) for x in r]); b=np.array([float(x['B_over_F']) for x in r])
    w=1/e**2; return (d*w).sum()/w.sum(), w.sum()**-.5, b.mean()
for (lo,hi,lab) in ((10,10.5,'10-10.5'),(10,11,'10-11')):
    X=[];Y=[];E=[];n=[]
    for v in vis:
        a,ea,_=agg(v,9,10); b,eb,bf=agg(v,lo,hi)
        y=(b-a)/a*100; e=np.hypot(eb,ea)/a*100
        X.append(bf);Y.append(y);E.append(e);n.append(v)
    X=np.array(X);Y=np.array(Y);E=np.array(E); w=1/E**2
    print(f"\n{lab} um minus 9-10 um, % of depth vs B/F in the bin")
    for v,x,y,e in zip(n,X,Y,E): print(f"  {v:5s} B/F {x:5.2f}  step {y:+6.2f} +- {e:4.2f} %")
    k=-(w*X*Y).sum()/(w*X*X).sum(); ek=(w*X*X).sum()**-.5
    chi=(w*(Y+k*X)**2).sum()
    print(f"  fit s = -k*B/F: k = {k:.3f} +- {ek:.3f} %, chi2 {chi:.1f} for 4 dof")
    c=(w*Y).sum()/w.sum(); ec=w.sum()**-.5; chi2=(w*(Y-c)**2).sum()
    print(f"  fit s = const: {c:+.2f} +- {ec:.2f} %, chi2 {chi2:.1f} for 4 dof")
    m=np.array([v!='W39' for v in n]); c=(w[m]*Y[m]).sum()/w[m].sum(); ec=w[m].sum()**-.5
    print(f"  four other visits, constant: {c:+.2f} +- {ec:.2f} %; chi2 {(w[m]*(Y[m]-c)**2).sum():.1f} for 3 dof; W39b minus that: {Y[0]-c:+.2f} +- {np.hypot(E[0],ec):.2f} %")
    m3=np.array([v in('W80','H209','W107') for v in n]); c3=(w[m3]*Y[m3]).sum()/w[m3].sum(); e3=w[m3].sum()**-.5
    print(f"  W80,H209,W107 constant: {c3:+.2f} +- {e3:.2f} %; chi2 {(w[m3]*(Y[m3]-c3)**2).sum():.1f} for 2 dof")
