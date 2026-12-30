"""Score CASCADe runs against the published spectrum: score.py TAG [TAG ...]. Depths in ppm, 25 bins 5-10 um, published nominal bins."""
import sys,numpy as np
W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight'
P='/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/HAT-P-12b/MIRI_LRS_Heinke.csv'
p=np.genfromtxt(P,delimiter=',',skip_header=1); pw=p[:,1]; r=p[:,4]; pub=r**2*1e6; perr=2*r*p[:,5]*1e6
sel=(pw>5)&(pw<10)
def fit(x,y,s,deg):
    A=np.vander(x-7.5,deg+1); C=np.linalg.inv((A/s[:,None]**2).T@A); c=C@(A.T@(y/s**2)); return c,np.sqrt(np.diag(C)),y-A@c
def load(tag):
    z=np.load(f'{W}/work/res/{tag}.npz'); f=1e4 if 'percent' in str(z['unit']) or '%' in str(z['unit']) or np.nanmedian(z['depth'])>.5 else 1e6
    o=np.argsort(np.ravel(z['wave'])); w=np.ravel(z['wave'])[o]; d=np.ravel(z['depth'])[o]*f; e=np.ravel(z['err'])[o]*f
    i=[int(np.nanargmin(abs(w-x))) for x in pw]; return d[i],e[i],np.ravel(z['wave1'])[np.argsort(np.ravel(z['wave1']))],np.ravel(z['depth1'])[np.argsort(np.ravel(z['wave1']))]*f
def score(d,s=perr,ref=pub):
    q=(d-ref)[sel]; x=pw[sel]; e=s[sel]
    c0,_,r0=fit(x,q,e,0); c1,s1,r1=fit(x,q,e,1)
    return dict(rms=np.sqrt(np.mean(r0**2)),rmsl=np.sqrt(np.mean(r1**2)),med=np.median(q),slope=c1[0],es=s1[0],chi0=np.sum((r0/e)**2),chi1=np.sum((r1/e)**2),r=np.corrcoef(d[sel],ref[sel])[0,1],q=q)
if __name__=='__main__':
    print('%-26s %6s %6s %7s %7s %6s %6s %5s | q5.1 q5.3 q9.7 q9.9 | err ratio blue mid red'%('tag','rms','rmsln','med','slope','chi0','chi1','r'))
    for t in sys.argv[1:]:
        d,e,_,_=load(t.rstrip('+'))
        if t.endswith('+'):
            z=np.load(f'{W}/work/res/{t[:-1]}.npz'); d,e=[np.array([v.ravel()[int(np.nanargmin(abs(z['wave1'].ravel()-x)))] for x in pw])*1e4 for v in (z['depth1'],z['err1'])]
        k=score(d); q=k['q']
        er=e/perr; b=[np.median(er[(pw>a)&(pw<c)]) for a,c in((5,6.6),(6.6,8.4),(8.4,10))]
        print('%-26s %6.0f %6.0f %7.0f %7.1f %6.1f %6.1f %5.2f | %5.0f %5.0f %5.0f %5.0f | %.2f %.2f %.2f'%(t,k['rms'],k['rmsl'],k['med'],k['slope'],k['chi0'],k['chi1'],k['r'],q[0],q[1],q[23],q[24],*b))
