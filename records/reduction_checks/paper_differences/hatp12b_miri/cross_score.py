"""Score the frozen setting (cut 120) crossed box/optimal x channels on/off against CASCADe on the whole 25-bin pattern and the slope."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hatp12b")
import glob,os,numpy as np,pandas as pd,engine as E,lcs
wv=lcs.pinned_bins()[:25].mean(1); c,ec=E.cascade_pub(); c,ec=c[:25]*1e6,ec[:25]*1e6; pub,ep=E.production_pub(); ep=ep*1e6
D={os.path.basename(f)[7:-4]:np.load(f)*1e6 for f in sorted(glob.glob("out/cross/depths_*.npy"))}
x=wv-wv.mean(); w=1/(ec**2+ep**2); w/=w.sum(); xb=(w*x).sum(); sl=lambda d:((w*(x-xb)*d).sum(-1))/(w*(x-xb)**2).sum(); mn=lambda d:(w*d).sum(-1)
print("CASCADe errors",ec.round(0)[[0,8,16,24]],"ours",ep.round(0)[[0,8,16,24]])
print("%-12s %8s %16s | %12s %12s %7s %7s"%("variant","mean","slope +- boot","chi2 mean rm","chi2 line rm","rms","med|r|/bar"))
for k,d in D.items():
    r=d[0]-c; m=mn(r); s=sl(r); b=d[1:]; res=r-m; l=res-s*(x-xb)
    print("%-12s %+8.0f %+8.0f +- %3.0f | %9.1f/24 %9.1f/23 %7.0f %7.2f"%(k,m,s,sl(b).std(ddof=1),(res**2/ec**2).sum(),(l**2/ec**2).sum(),res.std(),np.median(np.abs(res)/np.hypot(ec,ep))))
print("\npaired steps (same bootstrap blocks): slope, and drop of the mean-removed chi2 against CASCADe with its bootstrap spread")
chi=lambda d:(((d-c)-mn(d-c)[...,None])**2/ec**2).sum(-1)
for a,b in (("ramp6_std","ramp6_opt"),("on_o1_std","on_o1_opt"),("on_o2_std","on_o2_opt"),("off_o1_std","off_o1_opt"),("off_o2_std","off_o2_opt"),("on_o1_std","off_o1_std"),("on_o1_opt","off_o1_opt"),("on_o2_std","off_o2_std"),("on_o2_opt","off_o2_opt"),("on_o2_std","on_o1_std"),("off_o2_std","off_o1_std"),("on_o1_std","ramp6_std"),("on_o1_opt","ramp6_opt"),("on_o1_std","ramp6_opt"),("off_o2_std","ramp6_std")):
    p,q=D[a],D[b]; d=p-q; print("%-11s - %-11s slope %+5.0f +- %3.0f  mean %+5.0f +- %3.0f  chi2 %+6.1f +- %4.1f  rms of change %4.0f, corr of change with (CASCADe - second) %+.2f"%(a,b,sl(d[0]),sl(d[1:]).std(ddof=1),mn(d[0]),mn(d[1:]).std(ddof=1),chi(p[0])-chi(q[0]),(chi(p[1:])-chi(q[1:])).std(ddof=1),d[0].std(),np.corrcoef(d[0],c-q[0])[0,1]))
