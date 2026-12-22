from astroquery.mast import Observations; import os; O="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39drop/obs2/"; os.makedirs(O,exist_ok=True); Observations.TIMEOUT=200
for f in ("jw02783002001_03103_00001-seg001_mirimage_uncal.fits","jw02783002001_03102_00001-seg001_mirimage_uncal.fits","jw02783001001_04102_00001-seg001_mirimage_uncal.fits"):
    print(f,Observations.download_file("mast:JWST/product/"+f,local_path=O+f),flush=True)
