"""blank-sky law: residue/sum_w (e/s/pix) = m*sky - A*(N/40)^-p ; alternatives for the background window"""
import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
from scipy.optimize import least_squares
BAD=('jw05687','jw01053004','jw01033','jw02783001','jw0128','jw02667','jw03315','jw09033001','jw09033002','jw01536','jw07487007','jw06623')
s=star('WASP-39b'); wl=s['wl']; w=weights(s); N=w.sum(0); D=[]
for p in sorted(glob.glob(W+'out/jw*npz')):
    if any(q in p for q in BAD): continue
    z=np.load(p); g=GAIN/z['flat']; S,V,B=excess(z['mean']*g,z['err']*g,w); a=frame(z['mean']*g)
    D.append(dict(tag=p.split('/')[-1][2:11],ng=int(z['ngroups']),t0=float(z['t0']),S=S/N,V=V/N**2,B=B,a=a))
np.save(W+'work/D.npy',np.array([0]))
print('band: m(%)  A(e/s at N=40)  p   scatter of long ramps')
ng=np.array([d['ng'] for d in D]); tags=[d['tag'] for d in D]; res={}
for lo,hi in BANDS:
    r=(wl>=lo)&(wl<hi); y=np.array([np.nanmean(d['S'][r]) for d in D]); b=np.array([np.nanmean(d['B'][r]) for d in D]); er=np.array([np.sqrt(np.nansum(d['V'][r]))/r.sum() for d in D])
    f=lambda q:(q[0]*b/100-q[1]*(ng/40.)**-q[2]-y)/np.hypot(er,.0025*b)
    q=least_squares(f,[.9,1,1.3],loss='soft_l1'); J=np.sqrt(np.diag(np.linalg.inv(q.jac.T@q.jac)))
    L=(ng>=80)&np.array([not(t.startswith('02965')) for t in tags]); pc=100*y[L]/b[L]
    res[(lo,hi)]=q.x; print((lo,hi),'m=%.2f+-%.2f A=%.2f+-%.2f p=%.2f+-%.2f'%(q.x[0],J[0],q.x[1],J[1],q.x[2],J[2]),'| long: mean %.2f median %.2f sd %.2f sem %.2f n %d meas.err %.3f'%(pc.mean(),np.median(pc),pc.std(ddof=1),pc.std(ddof=1)/np.sqrt(L.sum()),L.sum(),np.median(100*er[L]/b[L])), 'corr with sky %.2f, date %.2f'%(np.corrcoef(b[L],pc)[0,1],np.corrcoef(np.array([d['t0'] for d in D])[L],pc)[0,1]))
print('A at N=5,10,29,40,100,150 (8-9):',[round(res[(8,9)][1]*(n/40)**-res[(8,9)][2],2) for n in(5,10,29,40,100,150)])
print('alternative background windows: residue % of sky, mean over long ramps (sd)')
L=[d for d in D if d['ng']>=80 and not d['tag'].startswith('02965')]
i=np.arange(49); opts={'ours |dx|>11 mean':((i<14)|(i>36),0),'|dx|>11 linear':((i<14)|(i>36),1),'|dx|>11 quadratic':((i<14)|(i>36),2),'|dx| 12-17':(((i>=8)&(i<14))|((i>36)&(i<=42)),0),'|dx| 12-17 linear':(((i>=8)&(i<14))|((i>36)&(i<=42)),1),'right only':(i>36,0),'|dx|>8':((i<17)|(i>33),0)}
for k,(mk,dg) in opts.items():
    o=[]
    for lo,hi in BANDS[:5]:
        r=(wl>=lo)&(wl<hi); v=[]
        for d in L:
            c=np.nanmean(d['a'][:,r],1); q=np.polyfit(i[mk]-25,c[mk],dg); ww=np.nanmean(w[:,r],1); v.append(100*np.nansum(ww*(c-np.polyval(q,i-25)))/ww.sum()/c[bgmask()].mean())
        o.append('%+.2f(%.2f)'%(np.mean(v),np.std(v,ddof=1)))
    print('%-20s'%k,*o)
