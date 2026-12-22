"""Not a retrieval: the record's two published PICASO best fits to the Eureka! spectrum (with and without SO2), fixed, one free offset, against each spectrum before and after."""
from lib import *
import csv
def rd(f):
    o=[]
    for l in open(f):
        v=l.replace(',',' ').split()
        try: o.append([float(x) for x in v[:2]])
        except ValueError: pass
    return np.array([x for x in o if len(x)==2])
f=sorted(glob.glob(str(W/'rec/ExtendedFigure3*/*.txt'))); M={('with SO2' if 'with_SO2' in q else 'without SO2'):rd(q) for q in f}; rows_=list(csv.DictReader(open(R/'sizes.csv')))
for k in ('Eur','SPA','Tib'):
    q=[r for r in rows_ if r['reduction']==k]; u,d,s,a=(np.array([float(r[c]) for r in q]) for c in('um','published_ppm','published_err','add_theirs_ppm'))
    for lab,sel in(('5-12 um',u<12),('5-10 um',u<10)):
        for nm,y in(('published',d),('corrected',d+a)):
            c={}
            for m,z in M.items(): b=np.array([1e4*z[(z[:,0]>=x-.125)&(z[:,0]<x+.125),1].mean() for x in u]); r=(y-b)[sel]; w=1/s[sel]**2; o=(r*w).sum()/w.sum(); c[m]=((r-o)**2*w).sum()
            print(k,lab,nm,'chi2 with SO2 %.1f, without %.1f, difference %.1f'%(c['with SO2'],c['without SO2'],c['without SO2']-c['with SO2']),'bins',sel.sum())
