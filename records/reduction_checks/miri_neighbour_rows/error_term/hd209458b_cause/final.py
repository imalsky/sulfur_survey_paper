"""Candidate general steps on data and on noise with the measured spectrum. final.py VISIT NSETS"""
import sys; from surlib import *
sg65=o.sg.copy(); t65=o.t.copy(); Yd=o.Y.copy(); S={'measured':make(own,sh,NS),'white':make(own*0,sh*0,NS)}; inj=300.
o.rhs(Yd); W0=o.fit(None,white=True); ref=None; keep={}
def ev(tag,fn,rows,raw=None):
    global ref
    for nm,Y in rows:
        o.rhs(Y); ns=Y.shape[1]//20; D=np.array([fn(j) for j in o.pos]); q=np.median(ratio(D[:,0].reshape(-1,ns,20),D[:,1].reshape(-1,ns,20)),0); r=fn(None)
        if nm=='data':
            ref=r if ref is None else ref; keep[tag+' d'],keep[tag+' e']=r; dd=r[0]-W0[0]; print('  %-44s data ratio %.2f | real err %.0f ppm, x%.2f of white fit, x%.2f of GP per bin | depth change from white fit: rms %.0f mean %+.0f max %.0f; from GP per bin rms %.0f mean %+.0f'%(tag,q[0],np.median(r[1]),np.median(r[1]/W0[1]),np.median(r[1]/ref[1]),dd.std(),dd.mean(),abs(dd).max(),(r[0]-ref[0]).std(),(r[0]-ref[0]).mean()),flush=True)
        else: z=r[0]/r[1]; print('  %-44s   sim %-9s ratio %.2f [%.2f-%.2f] | true error/quoted at real transit %.2f, |pull|<1 %.2f, mean pull %+.3f'%('',nm,np.median(q),*np.percentile(q,[16,84]),np.sqrt((z**2).mean()),(abs(z)<1).mean(),z.mean()),flush=True)
print('=====',v,'positions',len(o.pos))
rows=[('data',Yd),('measured',S['measured']),('white',S['white'])]
ev('white noise only',lambda j:o.fit(j,white=True),rows); ref=None
ev('GP per bin',lambda j:o.fit(j),rows); ev('GP, one length for 20 bins',lambda j:marg_shared(o,j)[:2],rows)
rg=('smooth','per'); ev('GP per bin + position',lambda j:o.fit(j,reg=rg),rows[:1]); ev('GP one length + position',lambda j:marg_shared(o,j,rg)[:2],rows[:1])
o.rebin(390.); Z=lambda Y:tbin(t65,[Y*np.tile(sg65,Y.shape[1]//20)],390.)[1][0]/np.tile(o.sg,Y.shape[1]//20); Ys=[('data',o.Y.copy())]+[(k,Z(Y)) for k,Y in S.items()]; assert len(Ys[1][1])==len(o.t),(len(Ys[1][1]),len(o.t))
ev('390 s means, white noise',lambda j:o.fit(j,white=True),Ys); ev('390 s means, GP per bin',lambda j:o.fit(j),Ys); ev('390 s means, GP one length',lambda j:marg_shared(o,j)[:2],Ys)
np.savez('final_%s.npz'%v,**keep)
