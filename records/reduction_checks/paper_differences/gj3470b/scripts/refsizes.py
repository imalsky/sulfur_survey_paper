import crds
from crds.client import api
for f in ["jwst_nircam_dark_0355.fits", "jwst_nircam_superbias_0141.fits", "jwst_nircam_readnoise_0157.fits", "jwst_nircam_mask_0063.fits", "jwst_nircam_dark_0444.fits", "jwst_nircam_flat_0603.fits"]:
    info = api.get_file_info("jwst_1093.pmap", f)
    print(f, int(info["size"]) / 1e6, "MB", info.get("description", "")[:80], info.get("useafter_date"))
