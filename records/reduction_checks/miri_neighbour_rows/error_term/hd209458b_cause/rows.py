"""HD209458b (and the others): flux per mpx of the folded position by detector row; box and optimal; sky; and what the pattern follows"""
from lib import *
from fold import harm
PP={'WASP-107b':389.7,'WASP-80b':401.6,'WASP-39b':389.7,'HD209458b':389.7,'HAT-P-12b':389.0}
for v in ('HD209458b',):
    b=bins(v); a=s3a(v); d=s3(v,('optspec','stdspec','optmask','medflux','x','wave_1d','y')); A=base(v,b); t=(b['t']-b['t'][0])*86400; i=a['i']
    o=np.argsort(d['x']); w=d['wave_1d'][o]; cy=clean(a['cy'])*1e3; H=harm(t,PP[v],3); h=np.linalg.pinv(np.c_[H,A]); T=H@(h[:6]@cy); q=np.linalg.pinv(np.c_[T-T.mean(),A])[0]
    out={}
    for k in ('optspec','stdspec'):
        f=d[k][i][:,o].astype(float); med=np.nanmedian(f,0); f=f/med
        s=1.4826*np.nanmedian(abs(np.diff(f,axis=0)),0)/2**.5; m=np.stack([median_filter(np.nan_to_num(f[:,j],nan=1.),21) for j in range(f.shape[1])],1); bad=np.logical_or(np.isnan(f),abs(f-m)>5*s); f=np.where(bad,m,f)
        out[k]=(q@f*1e6,s*1e6*np.sqrt(q@q),med)
    c,e,med=out['optspec']; cb,eb,mb=out['stdspec']; g=(w>5)&(w<10)&(d['x'][o]!=352)
    wm=lambda c,e,m:((c[m]/e[m]**2).sum()/(1/e[m]**2).sum(),(1/e[m]**2).sum()**-.5)
    print(v,'optimal, box flux/position ppm per mpx: 5-7.5 %s %s; 7.5-10 %s %s'%tuple(np.round(x,1) for x in (wm(c,e,g&(w<7.5)),wm(cb,eb,g&(w<7.5)),wm(c,e,g&(w>7.5)),wm(cb,eb,g&(w>7.5)))),' 10-12',np.round(wm(c,e,(w>10)&(w<12)),1))
    r=(c-wm(c,e,g)[0])/e; print(' row scatter about a constant: chi2/n %.2f'%((r[g]**2).mean()), 'lag1..8 autocorr',[round(np.mean(r[g][:-k]*r[g][k:])/np.mean(r[g]**2),2) for k in range(1,9)])
    sl=np.gradient(np.log(med),-1.); X=np.c_[np.ones(g.sum()),sl[g]]/e[g][:,None]; N=np.linalg.inv(X.T@X); bb=N@X.T@(c/e)[g]; print(' on dlnF/drow: const %.1f+-%.1f slope %.2f+-%.2f mpx-dispersion per mpx'%(bb[0],N[0,0]**.5,bb[1]*1e-3,N[1,1]**.5*1e-3))
    sk=np.nanmedian(a['sky'],1).astype(float); sk=clean(sk); print(' sky per mpx %.4f +- %.4f DN; median sky %.2f, median row flux %.0f'%(q@sk,sptp(sk)*np.sqrt(q@q),np.median(sk),np.median(med[g])),' width per mpx %.3f+-%.3f'%(q@clean(a['sy'])*1e3,sptp(clean(a['sy'])*1e3)*np.sqrt(q@q)))
    for lo in np.arange(5,12,.5):
        m=(w>=lo)&(w<lo+.5)&(d['x'][o]!=352); print('  %.1f um rows %d-%d opt %.1f+-%.1f box %.1f+-%.1f'%((lo,d['x'][o][m].min(),d['x'][o][m].max())+wm(c,e,m)+wm(cb,eb,m)))
    print(' largest rows (row, wave, ppm/mpx, sigma):',[(int(d['x'][o][j]),round(float(w[j]),2),round(c[j]),round(c[j]/e[j],1)) for j in np.argsort(-abs(r)*g)[:12]])
