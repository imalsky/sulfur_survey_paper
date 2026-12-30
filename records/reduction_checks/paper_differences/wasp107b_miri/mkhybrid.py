import shutil; from astropy.io import fits
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; src=P+"records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/MIRI_LRS_ECFs/jwst_miri_linearity_slitless_pmap1084_WASP107b.fits"
out=P+"scratch/overnight/w107miri/lin_custom_rows305up.fits"; shutil.copyfile(src,out)
b=fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_linearity_0032.fits",1)
with fits.open(out,mode="update") as h: h[1].data[:,:528+305,:]=b[:,:528+305,:]
