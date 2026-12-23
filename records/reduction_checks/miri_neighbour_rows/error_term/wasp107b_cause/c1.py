"""Decisive test: same rows, same noise, different grouping. Exchange across row boundaries cancels inside a run of neighbouring rows, survives in the same rows taken every other one."""
from a7 import *
def dips(o,Y,rate=30/24):
    """fake dip at each position by plain least squares (linear in Y): depth ppm, unit-white factor"""
    h=o.h; B=[o.q0,np.ones(o.n),h-h.mean()]+([np.exp(-rate*h)] if o.ramp else []); d=[];f=[]
    for j in o.pos:
        A=np.stack([o.Q[:,j]]+B,1); P=np.linalg.pinv(A)[0]; d.append(P@Y*1e6); f.append(np.sqrt(P@P)*1e6)
    return np.array(d),np.array(f)
if __name__=='__main__':
    print('ratio = rms fake-dip depth of groups of N rows / white-noise expectation (row white noise with its measured neighbour correlation); mean over groups removed at each position')
    for v in VIS:
        f,F,W,D,w,X,fl,o=prep(v,30); z=np.load('rows_'+v+'.npz'); d,u=dips(o,z['Y']); dt=np.median(np.diff(o.h)); Cw=W*1e-12/(2*dt); n=len(w); J0=np.arange(n)
        rng=np.random.default_rng(3); perm=rng.permutation(n)
        def score(groups,wt=None,sel=None):
            M=np.zeros((len(groups),n))
            for i,g in enumerate(groups): M[i,g]=fl[g]*(1 if wt is None else wt[i]); M[i]/=M[i].sum()
            q=d@M.T; e=np.sqrt(np.einsum('ij,jk,ik->i',M,Cw,M))[None]*u[:,None]; t=q/e; ww=1/e**2; mu=(ww*q).sum(1,keepdims=True)/ww.sum(1,keepdims=True); t=(q-mu)/e; k=len(groups); return np.sqrt((t**2).mean()*k/(k-1))
        out=[]
        for N in (1,2,4,8,16):
            res=[]
            con=[[J0[s+i*N:s+(i+1)*N] for i in range((n-s)//N)] for s in range(N)]
            con=[[g for g in c if X[g[-1]]-X[g[0]]==N-1] for c in con]; a=np.sqrt(np.mean([score(c)**2 for c in con]))
            alt=[]
            for s in range(2*N): alt+= [[J0[s+i*2*N:s+(i+1)*2*N][q::2] for i in range((n-s)//(2*N)) for q in (0,1)]]
            b=np.sqrt(np.mean([score(c)**2 for c in alt])) if N>1 else np.nan
            far=[[perm2[i*N:(i+1)*N] for i in range(n//N)] for perm2 in (rng.permutation(n) for _ in range(20))]; c_=np.sqrt(np.mean([score(c)**2 for c in far]))
            # Hann edges, same mean width
            h=[]
            if N>1:
                wh=np.sin(np.pi*(np.arange(2*N)+.5)/(2*N))**2
                for s in range(N): G=[J0[s+i*N:s+(i+2)*N] for i in range((n-s)//N-1)]; h.append(score(G,[wh]*len(G))**2)
            res='N %2d: neighbours %.2f | every other row %.2f | random rows %.2f | neighbours, soft edges %.2f'%(N,a,b,c_,np.sqrt(np.mean(h)) if h else np.nan); out.append(res)
        print('==',v); print('\n'.join('  '+r for r in out),flush=True)
