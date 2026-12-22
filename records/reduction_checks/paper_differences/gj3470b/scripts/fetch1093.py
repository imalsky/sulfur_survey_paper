import crds
fs = ["jwst_nircam_dark_0355.fits", "jwst_nircam_superbias_0141.fits", "jwst_nircam_readnoise_0157.fits", "jwst_nircam_mask_0063.fits", "jwst_nircam_flat_0603.fits"]
p = crds.api.dump_references("jwst_1093.pmap", fs)
for f in fs:
    print(f, p[f])
