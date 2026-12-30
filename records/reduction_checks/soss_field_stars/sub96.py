"""What the published WASP-96b record subtracted: its corrected stellar spectra (Zenodo 17065171) against our uncorrected ones, column by column,
and the transit depth of each data set measured the same simple way (in-transit over out-of-transit), so that no light-curve fit enters."""
import sys, io, zipfile, pickle, glob, numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter, gaussian_filter1d
O = sys.argv[1] + "/"; B = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/"
z = zipfile.ZipFile("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_17065171/WASP-96b_Zenodo.zip")
th = fits.open(io.BytesIO(z.read("WASP-96b_Zenodo/Light_Curves/WASP-96_box_spectra_fullres_contamcorr.fits"))); th.info()
us = fits.open(glob.glob(B + "inhouse_reductions/WASP-96b_SOSS/exotedrf/secondpass/*/Stage3/*fullres.fits")[0])
def get(h):
    n = {e.name.upper(): e for e in h[1:]}; f = np.asarray(n["FLUX O1"].data, float)
    try: w = .5 * (np.asarray(n["WAVE LOW O1"].data, float) + np.asarray(n["WAVE UP O1"].data, float))
    except KeyError: w = np.asarray(n["WAVE O1"].data, float)
    return f, (w[0] if w.ndim == 2 else w), np.asarray(n["TIME"].data, float)
ft, wt, tt = get(th); fu, wu, tu = get(us); print("theirs", ft.shape, "ours", fu.shape, "wavelengths at column 1000:", wt[min(1000, len(wt) - 1)], wu[1000], "times", tt[0], tu[0])
np.savez(O + "sub96.npz", ft=ft, wt=wt, tt=tt, fu=fu, wu=wu, tu=tu)
