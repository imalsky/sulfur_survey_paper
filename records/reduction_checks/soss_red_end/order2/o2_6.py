exec(open('o2_2.py').read().split("print('Barat: 2372")[0].split("S={'ours")[0])
import glob as gl
S={o:{k:v[()] for k,v in h5py.File(gl.glob(A+'/order%d/Stage5_white/*/*/*samples_white.h5'%o)[0]).items()} for o in (1,2)}
ub=[np.average(own(2,w[k2]),axis=0,weights=wt(2,k2))];rng=np.random.default_rng(0)
for o in (1,2):
    q=S[o];d=q['rp']**2*1e6;print('order',o,'white depth posterior',np.percentile(d,[16,50,84]).round(0),'corr rp-inc %.3f a-inc %.3f'%(np.corrcoef(q['rp'],q['inc'])[0,1],np.corrcoef(q['a'],q['inc'])[0,1]),'histogram of inc',np.histogram(q['inc'],bins=[86,86.5,87,87.25,87.5,87.75,88,88.25,88.5,89,89.5,90],density=True)[0].round(2))
    i=rng.integers(0,len(d),300);r=np.array([lin(2,[k2],al,(60546+q['t0'][j] if q['t0'][j]<10 else q['t0'][j],q['a'][j],q['inc'][j]),ub,step=True)[0,0] for j in i]);print('  order 2 bin depth over this orbit posterior: 16/50/84',np.percentile(r,[16,50,84]).round(0))
# order 2 chain reweighted to the order 1 orbit (same planet, same orbit)
from scipy.stats import gaussian_kde
z1=np.stack([S[1]['a'],S[1]['inc']]);K=gaussian_kde(z1[:,rng.integers(0,z1.shape[1],3000)]);j=rng.integers(0,len(S[2]['a']),40000);W=K(np.stack([S[2]['a'][j],S[2]['inc'][j]]));d=S[2]['rp'][j]**2*1e6;s=np.argsort(d);cw=np.cumsum(W[s])/W.sum();print('order 2 white depth, both orders sharing one orbit: %s; inc %.2f'%(np.interp([.16,.5,.84],cw,d[s]).round(0),np.average(S[2]['inc'][j],weights=W)),'effective samples %.0f'%(W.sum()**2/(W**2).sum()))
g=pd.read_csv(gl.glob(A+'/exotedrf/firstpass/pipeline_outputs_directory/Stage2/*centroids.csv')[0],comment='#');F=fits.open(gl.glob(A+'/exotedrf/firstpass/pipeline_outputs_directory/Stage2/*deepframe.fits')[0])[1].data
c=x[k2];cy=g['ypos o2'].values[c].astype(float);dy=np.arange(-32,33);im=np.array([np.interp(cy[i]+dy,np.arange(256),F[:,c[i]]) for i in range(len(c))]);ap=im[:,abs(dy)<=17].sum(1)
print('columns',c.min(),c.max(),'distance to order 1, rows: min %.0f'%(cy-g['ypos o1'].values[c]).min());print('profile / peak',dict(zip(dy[::4],(np.median(im/im.max(1)[:,None],0)[::4]).round(4))))
for a,b in ((-30,-21),(21,30)): e=np.median(im[:,(dy>=a)&(dy<=b)],1)*35/ap;print('rows %d to %d scaled to 35 rows / aperture: median %.4f, 95%% %.4f, max %.4f at col %d; bin mean %.4f'%(a,b,np.median(e),np.percentile(e,95),e.max(),c[np.argmax(e)],np.sum(e*ap)/ap.sum()))
from scipy.ndimage import median_filter as mf
s=ap/mf(ap,61);print('narrow bumps in the aperture flux above a 61-col median: max %.3f at col %d, columns above +5%%: %d'%(s.max(),c[np.argmax(s)],(s>1.05).sum()));print('dilution needed: from order 1 orbit value 2347 to 2372 %.1f%%, from 2293 %.1f%%'%((2372/2347-1)*100,(2372/2293-1)*100))
