from o2 import *
BOR=dict(inc=87.49,ecc=(.052162,141.11));al=n>=6;post=n>=STEP;t,x,w,f=D[2]
k2=np.flatnonzero((w>=LO)&(w<HI));kall=np.flatnonzero((w>=.6)&(w<1.02));k1=np.arange(len(D[1][1]));print('columns in bin',len(k2),'flux-weighted wave %.3f'%np.average(w[k2],weights=np.nanmedian(f[:,k2],0)))
S=lambda q:' '.join('%s %.5g'%(z,q[z]-(60546.652 if z=='t0' else 0)) for z in ('depth','e','t0','a','inc','u1','u2','rms') if z in q)
print('\nWHITE FITS, free quadratic LD');W={}
for nm,o,k in (('o1 all',1,k1),('o2 .6-1.02',2,kall),('o2 bin',2,k2)):
    for tag,us,kw in (('Borsato inc, no step',al,dict(**BOR)),('Borsato inc, step',al,dict(step=True,**BOR)),('Borsato inc, post kink',post,dict(**BOR)),('Borsato inc e=0, no step',al,dict(inc=87.49)),('inc free, step',al,dict(step=True)),('inc free, no step',al,dict())):
        W[nm,tag]=q=white(o,k,us,full=True,**kw);print('%-11s %-26s'%(nm,tag),S(q),flush=True)
O=lambda q,inc=None:(q['t0'],q['a'],q.get('inc',inc));ours2=tuple(orb['order2'][z] for z in ('t0_bmjd','a_rs','inc'));ours1=tuple(orb['order1'][z] for z in ('t0_bmjd','a_rs','inc'))
cols=[np.array([i]) for i in k2];uc=ldat(w[k2]);ub=[np.average(uc,axis=0,weights=np.nanmedian(f[:,k2],0))]
bins=[np.flatnonzero((w>=a)&(w<b)) for a,b in zip(wl,wh) if b<=HI+.004 and a>=LO-.004];bins=[b for b in bins if len(b)];ur=[ldat(w[b]).mean(0) for b in bins]
print('\nSPECTROSCOPIC, fixed MPS-ATLAS LD, bin %.3f-%.3f; our LD at bin'%(LO,HI),np.round(ub,3),'\n%-52s one summed curve | R100 bins, w.mean | columns, w.mean'%'')
def show(tag,use,O_,**kw):
    a=lin(2,[k2],use,O_,ub,**kw)[0];b=wmean(lin(2,bins,use,O_,ur,**kw));c=wmean(lin(2,cols,use,O_,uc,**kw));print('%-52s %6.0f +- %2.0f | %6.0f +- %2.0f | %6.0f +- %2.0f'%(tag,*a,*b,*c),flush=True)
E_=BOR['ecc'];B2=lambda t_: (W['o2 .6-1.02',t_]['t0'],W['o2 .6-1.02',t_]['a'],87.49);B1=lambda t_:(W['o1 all',t_]['t0'],W['o1 all',t_]['a'],87.49)
show('ours: order 2 orbit, step',al,ours2,step=True);show('ours, order 1 orbit, step',al,ours1,step=True);show('ours, no step',al,ours2);show('ours, post kink only',post,ours2);show('ours, step + quadratic baseline',al,ours2,step=True,quad=True)
for tg in ('Borsato inc, no step','Borsato inc, step','Borsato inc, post kink'): show('o2 white orbit ('+tg+'), step',al,B2(tg),ecc=E_,step=True)
q=W['o2 .6-1.02','Borsato inc, no step'];show('THEIRS: CM from o2 white (Borsato, no step)',al,B2('Borsato inc, no step'),ecc=E_,cm=q['cm'])
q=W['o2 .6-1.02','Borsato inc, post kink'];show('THEIRS: trimmed before the kink',post,B2('Borsato inc, post kink'),ecc=E_)
show('CM from o2 white (Borsato, step in white)',al,B2('Borsato inc, step'),ecc=E_,cm=W['o2 .6-1.02','Borsato inc, step']['cm'])
show('CM from o1 white (Borsato, no step), o1 orbit',al,B1('Borsato inc, no step'),ecc=E_,cm=W['o1 all','Borsato inc, no step']['cm'])
show('CM o1 with o2 orbit',al,B2('Borsato inc, no step'),ecc=E_,cm=W['o1 all','Borsato inc, no step']['cm'])
