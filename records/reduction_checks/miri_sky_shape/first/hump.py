"""Split the star's column response into a straight gradient and the sky's curved part (what is left of the sky shape after its own straight line): h = 1 flat error, 0 extra light. Errors: residual bootstrap in blocks of 4 neighbouring positions."""
import pickle,numpy as np
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; R=pickle.load(open(B+"resp.pkl","rb")); BN=("222-241","242-261","262-289","290-319","320-379"); rng=np.random.default_rng(3)
for flat in (0,1):
    for i,b in enumerate(BN):
        out=[]; 
        for ep in ("2022-06","2022-07","2023-02","2024-03"):
            cen,y,X=R[flat,ep,i]; o=np.argsort(cen); cen,y,X=cen[o],y[o],X[o]; ok=abs(y)<.05; cen,y,X=cen[ok],y[ok],X[ok]; z=(cen-36)/20; L=np.column_stack([np.ones(len(z)),z]); H=X-L@np.linalg.lstsq(L,X,rcond=None)[0]; A=np.column_stack([L,H]); q=np.linalg.lstsq(A,y,rcond=None)[0]; r=y-A@q; n=len(y); bs=[]
            for _ in range(500):
                k=np.concatenate([np.arange(a,a+4) for a in rng.integers(0,n-3,n//4+1)])[:n]; bs.append(np.linalg.lstsq(A,A@q+r[k]*rng.choice([-1,1]),rcond=None)[0][2])
            out.append((q[2],np.std(bs),100*q[1],100*H.std()))
        v=np.array(out); w=1/v[:,1]**2; m=(v[:,0]*w).sum()/w.sum(); print("flat" if flat else "none",b,"h by epoch"," ".join("%.2f(%.2f)"%(a[0],a[1]) for a in v),"mean %.2f +- %.2f, chi2 %.1f/3"%(m,w.sum()**-.5,((v[:,0]-m)**2*w).sum()),"star gradient %.2f %% per 20 columns, sky curved part rms %.2f %%"%(v[:,2].mean(),v[:,3].mean()))
