from astroquery.mast import Observations; Observations.TIMEOUT=300; import os
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/ff/"; os.makedirs(B,exist_ok=True)
t=Observations.query_criteria(obs_collection="JWST",instrument_name="MIRI/SLITLESS",filters="P750L",proposal_id=["1528","4490","1042"])
for r in t:
    i=str(r["obs_id"]); p=B+i+"_rate.fits"
    if i.endswith("mirimage") and not os.path.exists(p):
        s=Observations.download_file("mast:JWST/product/"+i+"_rate.fits",local_path=p)
        if s[0]!="COMPLETE": print("FAIL",i,s)
print(len(os.listdir(B)))
