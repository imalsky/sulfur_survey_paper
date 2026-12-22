import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
import csv
LONG=['jw01053009001','jw02783002001','jw03548005001','jw02961002001','jw07487011001','jw07487008001','jw04818010001','jw09033005001','jw09033006001']
A={(5,6):(1.36,.9),(6,7):(.87,1.43),(7,8):(.77,1.41),(8,9):(.64,1.32),(9,10):(2.01,.99)}; sA=.3
NG={'WASP-39b':100,'HAT-P-12b':150,'WASP-107b':40,'WASP-80b':29,'HD209458b':7}; TI={k:v*.159 for k,v in NG.items()}
out={}
for t in NG:
    s=star(t); wl=s['wl']; w=weights(s); N=w.sum(0); R=[]
    for tag in LONG:
        z=np.load(glob.glob(W+f'out/{tag}*npz')[0]); g=GAIN/z['flat']; S,V,B=excess(z['mean']*g,z['err']*g,w,c=s['ctr']); R.append(S/B)
    R=np.array(R)
    sp=list(csv.DictReader(open(glob.glob(f'{ROOT}{t}_MIRI_LRS/spectrum/*.csv')[0]))); col=list(sp[0].keys()); W0=np.array([float(x['wave']) for x in sp]); k=np.array([float(x['rp/rs']) for x in sp]); kh=np.array([float(x['rp/rs_err_low']) for x in sp])
    line=[]
    for lo,hi in BANDS[:5]:
        r=(wl>=lo)&(wl<hi)&np.isfinite(R).all(0); F=s['opt'][r].sum(); d=np.mean(k[(W0>lo)&(W0<hi)]**2); q=(W0>lo)&(W0<hi); sig=1e6*np.sqrt(((2*k[q]*kh[q])**2).sum())/q.sum()
        f=np.array([(x[r]*s['sky'][r]).sum()/F for x in R]); a,p=A[(lo,hi)]; add=a*(NG[t]/40)**-p; fa=add*TI[t]*N[r].sum()/F
        c=lambda f_:1e6*d*f_/(1-f_)
        m=c(f.mean()); sd=c(f.std(ddof=1)); tot=np.hypot(sd,np.hypot(.1*m,.3*c(fa) if fa<.5 else np.nan))
        line.append('%3.0f sd%2.0f tot%2.0f | with ramp term %3.0f | fit err %3.0f'%(m,sd,tot,c(f.mean()-fa),sig))
    print(t); [print('  ',b,l) for b,l in zip(BANDS,line)]
