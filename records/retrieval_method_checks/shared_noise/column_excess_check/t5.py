import numpy as np
from exc import hp
C=np.load("cube_HD189733b_F322W2.npy",mmap_mode='r'); z=np.load("d_HD189733b_F322W2.npz"); xs=z['x'].astype(int); A=np.asarray(C).astype(float)
bg=np.r_[5:21,50:63]; F=A[:,2]-A[:,0]; F=F-F[:,bg].mean(1,keepdims=True)
r=z['res'].astype(float)
def nz(S):
    S=S/np.median(S,0); S=S-1; d=np.diff(S,axis=0); return hp(d.T,41)
rs=hp(np.diff(r,axis=0).T,41)
for hw in (1,2,4,7):
  S=F[:,35-hw:36+hw].sum(1)
  for off in (-2,-1,0,1,2):
    q=nz(S[:,np.clip(xs+off,0,2047)]); 
    print(hw,off,round(np.median([(q[i]*rs[i]).sum()/np.sqrt((q[i]**2).sum()*(rs[i]**2).sum()) for i in range(200,1500)]),3), end=' | ')
  print()
for lag in (-2,-1,1,2): q=nz(F[:,31:40].sum(1)[:,xs]); print(lag,round(np.median([(np.roll(q[i],lag)*rs[i]).mean()/(q[i].std()*rs[i].std()) for i in range(200,1500)]),3))
