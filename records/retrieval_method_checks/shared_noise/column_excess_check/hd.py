import glob
from astropy.io import fits
D="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
for v in ["HD189733b_F322W2","HD209458b_F322W2","HD189733b_F444W","HD209458b_F444W","WASP-80b_F322W2","WASP-107b_F322W2"]:
    fs=sorted(glob.glob(D+v+"/uncal/*uncal.fits")); print(v,len(fs))
    if fs:
        h=fits.open(fs[0]); a=h[0].header; print({k:a.get(k) for k in "NGROUPS NINTS NFRAMES GROUPGAP READPATT TGROUP TFRAME SUBARRAY SUBSTRT1 SUBSTRT2 SUBSIZE1 SUBSIZE2 NOUTPUTS XREF_SCI YREF_SCI CRDS_CTX".split()}); print([ (x.name,getattr(x,'shape','')) for x in h])
