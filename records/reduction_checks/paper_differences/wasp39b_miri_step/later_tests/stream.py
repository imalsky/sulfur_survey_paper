"""Download one uncal segment at a time, turn it into a window cube with win.py, delete the segment. usage: stream.py PROGRAM OBS TAG"""
import sys,os,subprocess,glob,shutil,numpy as np
from astroquery.mast import Observations; Observations.TIMEOUT=300
p,o,tag=sys.argv[1:]; D="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39drop/"; T=D+"seg_"+tag+"/"
t=Observations.query_criteria(obs_collection="JWST",proposal_id=p); g=Observations.get_product_list(t[[f"{int(o):03d}" in str(i)[8:12] or str(i).startswith(f"jw{int(p):05d}{int(o):03d}") for i in t["obs_id"]]])
N=sorted({(str(q["productFilename"]),int(q["size"])) for q in g if str(q["productFilename"]).endswith("mirimage_uncal.fits") and str(q["productFilename"]).startswith(f"jw{int(p):05d}{int(o):03d}001_04103")}); print(N,flush=True); parts=[]
for f,s in N:
    out=D+f"{tag}_{f.split('seg')[1][:3]}.npy"; parts.append(out)
    if os.path.exists(out): continue
    st=os.statvfs(D); shutil.rmtree(T,ignore_errors=True); os.makedirs(T)
    for k in range(3):
        r=Observations.download_file("mast:JWST/product/"+f,local_path=T+f,cache=False); 
        if abs(os.path.getsize(T+f)-s)<=2880: break
        print("size",os.path.getsize(T+f),s,flush=True)
    else: raise SystemExit("bad download")
    subprocess.run([sys.executable,"-E","-s",D+"win.py",T,out],check=True); shutil.rmtree(T)
np.save(D+tag+".npy",np.concatenate([np.load(x) for x in parts])); m=[np.load(x.replace(".npy","_meta.npz")) for x in parts]
np.savez(D+tag+"_meta.npz",edges=m[0]["edges"],t=np.concatenate([a["t"] for a in m]),ramp=np.mean([a["ramp"] for a in m],0),tg=m[0]["tg"],ng=m[0]["ng"])
for x in parts: os.remove(x); os.remove(x.replace(".npy","_meta.npz"))
print("DONE",tag,flush=True)
