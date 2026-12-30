"""Global-optimum (r1-profile) depths of profile_all.py against the published Eureka! spectrum."""
import glob

import h5py
import numpy as np

Z = (
    "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/"
    "unpacked/miri_lrs_zenodo/miri_lrs_zenodo/Figure2_Spectra/spectra/Eureka!-wasp-39b-spectrum.h5"
)
f = h5py.File(Z)
w = f["wavelength"][()]
d = f["dppm"][()]
lo = w < 10
hi = np.logical_not(lo)
print("published Eureka! mean 5-10 um (20 bins): %.1f   past 10 um (8 bins): %.1f" % (d[lo].mean(), d[hi].mean()))
M = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2/"
for fn in sorted(glob.glob(M + "profile_all_run_*.csv")):
    a = np.genfromtxt(fn, delimiter=",", names=True)
    l = a["wave"] < 10
    print(
        "%-60s global-opt minus published: 5-10 um %+7.1f   >10 um %+7.1f"
        % (fn.split("/")[-1], a["depth"][l].mean() - d[lo].mean(), a["depth"][~l].mean() - d[hi].mean())
    )
