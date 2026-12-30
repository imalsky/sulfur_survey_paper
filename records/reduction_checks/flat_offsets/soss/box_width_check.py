"""Which box width did the ERS supreme-SPOON box spectra use? Median flux per column (all integrations): ERS over
ours at box 35 (V0) and at box 25 (V4), in four column ranges (no wavelength matching: the same detector columns,
since both use the same SUBSTRIP256 frame and our time axis equals theirs)."""
import h5py, numpy as np
from astropy.io import fits
S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/soss"
E = ("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_7709712_WASP-39b_SOSS_ERS/"
     "unpacked/zenodo_upload/zenodo_upload/2_STELLAR_SPECTRA/2.1_ALL_STELLAR_SPECTRA/supreme-SPOON_box_stellar_spectra.h5")
with h5py.File(E) as h:
    fe = np.nanmedian(h["flux_order_1"][()], 0); we = np.nanmedian(0.5 * (h["wavelength_lower_order_1"][()] + h["wavelength_upper_order_1"][()]), 0)
B = "pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits"
for name in ("V0_control", "V4_box25"):
    with fits.open(f"{S}/var/{name}/{B}") as x:
        fo = np.nanmedian(x[3].data, 0); wo = np.nanmedian(0.5 * (x[1].data + x[2].data), 0)
    r = fe / fo
    print(name, "max |wave diff| um", f"{np.nanmax(np.abs(we - wo)):.2e}", "; ERS/ours median by columns:",
          " ".join(f"{a}-{b}: {np.nanmedian(r[a:b]):.4f}" for a, b in ((50, 500), (500, 1000), (1000, 1500), (1500, 2000))))
