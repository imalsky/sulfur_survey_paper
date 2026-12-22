"""Is the light outside the trace stationary, where, and is it background-shaped? On ctl_noint (integration 1/f off): median light curve of rings by distance from the nearest trace, 1-D fit L(t)=L0(1-k(1-w)); stationary part L0(1-k)."""
import numpy as np,warnings; warnings.simplefilter("ignore"); P=np.load("predict.npz"); s=np.load("star.npz"); b=np.load("emul6/ctl_noint/cube.npy",mmap_mode="r"); w=P["w"]; wave=P["wave"]
y=np.arange(256)[:,None]; dist=np.minimum(abs(y-np.nan_to_num(s["t1"],nan=-999)),abs(y-np.nan_to_num(s["t2"],nan=-999))); up=y>np.nan_to_num(s["t1"],nan=-999); import pandas as pd,glob
A="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/exotedrf/firstpass/"; c=pd.read_csv(glob.glob(A+"pipeline_outputs_directory/Stage2/*centroids.csv")[0],comment="#"); t3=np.full(2048,-999.); t3[c.xpos.astype(int)]=np.nan_to_num(c["ypos o3"],nan=-999); d3=abs(y-t3); ok=(y<252)&(d3>20)
X=np.c_[1-w,np.ones(537),np.linspace(-1,1,537)]; C=np.linalg.inv(X.T@X)
bgm=np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/soss/M_over_flat.npy"); bgm=bgm.squeeze()
print("columns wave | ring (rows from nearest trace): level L0, stationary part L0(1-k), DN/s per pixel | background model level")
for a in range(100,2000,240):
    m=np.zeros((256,2048),bool); m[:,a:a+240]=1; out=[]
    for r0,r1 in ((14,20),(20,27),(27,40),(40,60),(60,90),(90,250)):
        q=m&ok&(dist>=r0)&(dist<r1)
        if q.sum()<400: out.append("%d-%d: -"%(r0,r1)); continue
        iy,ix=np.where(q); L=np.array([np.nanmean(np.clip(np.array(b[i])[iy,ix],np.nanpercentile(s["S"][iy,ix],2)-5,np.nanpercentile(s["S"][iy,ix],98)+5)) for i in range(537)]); p=C@X.T@L; e=(L-X@p).std()*C[0,0]**.5; out.append(f"{r0}-{r1}: {p[1]:.2f}, {p[1]+p[0]:+.2f}+-{e:.2f}")
    print(f"{a:5d} {wave[a+120]:.2f} | "+" | ".join(out)+f" | {np.nanmedian(np.where(m&ok,bgm,np.nan)):.2f}",flush=True)
be=np.nanmean(P["Beff"],0); g=np.nanmedian(np.where(P["mask"],np.nan,bgm),0); k=np.isfinite(be)&np.isfinite(g); print("B_eff against the background model along the columns: corr %.2f, fraction of the background %.3f"%(np.corrcoef(be[k],g[k])[0,1],(be[k]*g[k]).sum()/(g[k]**2).sum()))
