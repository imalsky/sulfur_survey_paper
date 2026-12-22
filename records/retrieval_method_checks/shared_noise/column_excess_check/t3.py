import numpy as np
C=np.load("cube_HD189733b_F322W2.npy",mmap_mode='r'); A=np.asarray(C[:,:,:,600:1000]).astype(float); d=A[:,2]-A[:,0]
def sd(x): e=np.diff(x,axis=0); return 1.4826*np.median(abs(e-np.median(e,0)),0)/2**.5
print("per-row sd of bin-avg L3-L1 (median over cols), and photon expectation at gain 1.8, 29 ints")
for r in list(range(4,12))+list(range(26,46))+[50,55,60]:
    m=np.median(d[:,r]); x=d[:,r]; h=x-np.median(x,1,keepdims=True)*0; hh=x-np.array([np.convolve(q,np.ones(21)/21,'same') for q in x]); print(r,round(m,1),"sd",np.round(np.median(sd(x)),2),"after local x mean",np.round(np.median(sd(hh)[30:-30]),2),"phot",np.round((max(m,0)/1.8/29)**.5,2))
