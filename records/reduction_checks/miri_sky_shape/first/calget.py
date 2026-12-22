"""calget.py PROG OBS TAG: stream the public calints of a MIRI LRS slitless visit, keep rows 200-393 of SCI (NaN where DQ is odd) and the BJD mid-times."""
import sys,os,numpy as np; from astroquery.mast import Observations; from astropy.io import fits; Observations.TIMEOUT=300
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; pr,ob,tag=sys.argv[1:]
t=Observations.query_criteria(obs_collection="JWST",instrument_name="MIRI/SLITLESS",filters="P750L",proposal_id=pr); t=t[[("jw%05d"%int(pr) in str(r["obs_id"])) for r in t]]
pl=Observations.get_product_list(t); u=sorted({str(r["dataURI"]) for r in pl if str(r["productFilename"]).endswith("_calints.fits") and "crfints" not in str(r["productFilename"]) and str(r["productFilename"]).startswith("jw%05d%03d"%(int(pr),int(ob))) and "-seg" in str(r["productFilename"])}); print(len(u),u[:3],flush=True); X=[];T=[]
for q in u:
    p=B+tag+"_tmp.fits"; s=Observations.download_file(q,local_path=p,cache=False); assert s[0]=="COMPLETE",s
    with fits.open(p,memmap=False) as h:
        if h["SCI"].data.shape[0]<11: print("skip",q); os.remove(p); continue
        x=h["SCI"].data[:,200:394].astype(np.float32); x[(h["DQ"].data[:,200:394]&1)>0]=np.nan; X.append(x); it=h["INT_TIMES"].data; T.append(np.asarray(it["int_mid_BJD_TDB"],float)); a=h[0].header; print(q.split("/")[-1],x.shape,a.get("CAL_VER"),a.get("CRDS_CTX"),a.get("R_FLAT"),h["SCI"].header.get("BUNIT"),flush=True)
    os.remove(p)
t=np.concatenate(T); np.savez(B+tag+"_cal.npz",X=np.concatenate(X),t=t); print(t.shape,t[0])
