exec(open('o2_2.py').read().split("print('Barat: 2372")[0])
print('--- LD grids: fixed LD in the bins only, orbits as named')
for q,ld in S.items():
    if ld is own: continue
    run('our orbits, our step | '+q,ld,ours[1],ours[2],(0.,90.),step=True);run('their orbit, CM | '+q,ld,OB(W1),OB(W2),BOR[1],W1['cm'],W2['cm'])
ub=[np.average(own(2,w[k2]),axis=0,weights=wt(2,k2))];q=lambda tag,r:print('%-66s %5.0f +- %2.0f  (change %+.0f)'%(tag,r[0,0],r[0,1],r[0,0]-B0),flush=True)
O_=ours[2];B0=lin(2,[k2],al,O_,ub,step=True)[0,0];z=lambda **k:lin(2,[k2],k.pop('use',al),k.pop('O',O_),ub,**k)
print('\n--- one change at a time from our fit (%.0f)'%B0)
print('white fit LD: ours fixed MPS-ATLAS, inclination free')
for o,k in ((1,k1),(2,kall)):
    uw=np.average(own(o,D[o][2][k]),axis=0,weights=wt(o,k));r=white(o,k,al,u=uw,step=True);print('  order',o,'fixed LD',uw.round(3),'inc %.3f a %.3f depth %.0f rms %.3f'%(r['inc'],r['a'],r['depth'],r['rms']));q('  bin on that orbit',z(O=(r['t0'],r['a'],r['inc']),step=True))
for s in (165,190,240,265,292):
    import o2;st=(n>=s)*1.;q('step at %d'%s,z(extra=[st]))
for c in (0,20,60,120,300,450): q('trim the first %d'%c,z(use=n>=c,step=True))
h=(t-O_[0])*24
q('mask 0.3-0.65 h after mid-transit (possible spot crossing)',z(use=al&np.logical_not((h>.3)&(h<.65)),step=True));q('mask 1.0-1.3 h',z(use=al&np.logical_not((h>1.)&(h<1.3)),step=True))
for tau in (.01,.03): q('exponential ramp, tau %.2f d'%tau,z(extra=[np.exp(-(t-t[0])/tau)],step=True))
q('order 1 white residual as a regressor',z(extra=[W1s['cm']],step=True))
c=pd.read_csv(glob.glob(A+'/exotedrf/secondpass/pipeline_outputs_directory/Stage2/*stability.csv')[0]).values;T=tm(t,.0483,*O_,ub[0])
print('PCA components: correlation with the transit',[round(float(np.corrcoef(c[:,i],T)[0,1]),2) for i in range(8)],'norms',(c**2).sum(0).round(3)[:4])
f0=f.copy();f1=D[1][3].copy()
def rem(ix):
    V=c[:,ix];V=V/np.sqrt((V**2).sum(0))
    for o,F in ((2,f0),(1,f1)): F_=np.where(np.isnan(F),np.nanmedian(F,0),F);D[o]=(*D[o][:3],F_-V@(V.T@F_))
for ix in ([1],[2],[3],[1,2],[1,2,3],[1,2,3,4,5,6,7,8,9]):
    rem(ix);r1=lin(1,b1,al,ours[1],[np.average(own(1,D[1][2][k]),axis=0,weights=wt(1,k)) for k in b1],step=True);q('PCA components %s removed (exoTEDRF method); order 1 mean minus Barat %+.0f'%([i+1 for i in ix],np.average(r1[:,0]-dp,weights=ep**-2.)),z(step=True))
rem([1,2,3]);W2c=white(2,kall,al,inc=BOR[0],ecc=BOR[1],full=True);W1c=white(1,k1,al,inc=BOR[0],ecc=BOR[1],full=True);run('ALL THEIRS: PCA 2-4 removed, their orbit, CM',own,OB(W1c),OB(W2c),BOR[1],W1c['cm'],W2c['cm'])
D[1]=(*D[1][:3],f1);D[2]=(*D[2][:3],f0)
print('\n--- contamination: depth along order 2, order 1 orbit and step');ch=[np.flatnonzero((w>=a)&(w<a+.03)) for a in np.arange(.642,1.02,.03)];uu=[np.average(own(2,w[k]),axis=0,weights=wt(2,k)) for k in ch];r=lin(2,ch,al,ours[1],uu,step=True)
for k,v in zip(ch,r): print('  %.3f um cols %d-%d: %.0f +- %.0f'%(w[k].mean(),x[k].min(),x[k].max(),*v))
i=np.array([w[k].max()<.835 for k in ch]);m=np.average(r[i,0],weights=r[i,1]**-2.);print('  chi2 to a constant below .835: %.1f of %d'%((((r[i,0]-m)/r[i,1])**2).sum(),i.sum()))
ov=[np.flatnonzero((D[o][2]>.86)&(D[o][2]<1.02)) for o in (1,2)];print('  overlap .86-1.02: order 1 %.0f +- %.0f, order 2 %.0f +- %.0f'%tuple(np.r_[tuple(lin(o,[k],al,ours[1],[np.average(own(o,D[o][2][k]),axis=0,weights=wt(o,k))],step=True)[0] for o,k in zip((1,2),ov))]))
d=fits.open(glob.glob(A+'/exotedrf/firstpass/pipeline_outputs_directory/Stage2/*deepframe.fits')[0]);print(d.info());g=pd.read_csv(glob.glob(A+'/exotedrf/firstpass/pipeline_outputs_directory/Stage2/*centroids.csv')[0]);print(g.head(2).to_string(),g.shape)
print('\n--- orbits of the two orders in every SOSS visit')
for p in sorted(glob.glob(R+'data/inhouse_reductions/*_SOSS/orbit.json')):
    j=json.load(open(p))['detectors'];print(p.split('/')[-2],{o:' '.join('%s %.3f+-%.3f'%(z,e['median'],e['err_hi']) for z,e in j[o]['estimates'].items() if z in ('a','inc')) for o in j if 'estimates' in j[o]})
