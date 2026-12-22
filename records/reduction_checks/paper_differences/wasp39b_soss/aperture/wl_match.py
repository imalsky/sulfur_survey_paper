"""Write NAME/crds_wl.fits: the CRDS-position extraction with the ERS wavelength of each column (both orders)."""
import sys; O="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch"; sys.path[:0]=[O+p for p in ("/overnight/soss","/depth_offsets","/depth_offsets/round2")]
import numpy as np,h5py; from astropy.io import fits; import wasp39_soss_stage3 as S3
with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h: W={o:(h[f"wavelength_lower_order_{o}"][0],h[f"wavelength_upper_order_{o}"][0]) for o in (1,2)}
for p in sys.argv[1:]:
    with fits.open(p+"/crds.fits") as f:
        for o in (1,2):
            k=1+4*(o-1)
            for j in (0,1): print("order",o,"ours minus ERS wavelength nm",round(float(np.nanmedian((f[k+j].data[0]-W[o][j])*1e3)),3)); f[k+j].data=np.tile(W[o][j],(537,1)).astype(f[k+j].data.dtype)
        f.writeto(p+"/crds_wl.fits",overwrite=True)
