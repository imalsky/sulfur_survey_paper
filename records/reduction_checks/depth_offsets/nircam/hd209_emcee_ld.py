"""Weighted mean of the emcee free-limb-darkening depth shifts of HD 209458b F444W (all 25 channels, our orbit and
clip) logged in records/reduction_checks/HD209458b_checks/f444w_errors/ld_posterior_all.log."""
import re
import numpy as np, pandas as pd
L = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors/ld_posterior_all.log").read()
s = np.array([float(x) for x in re.findall(r"free-LD rp shift ([+-][\d.]+) ppm", L)])
b = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/nircam/bins_HD209458b_F444W.csv")
w = 1 / (b.e_ours**2 + b.e_pub**2)
print(len(s), "emcee free-LD depth shift: wmean %.1f +- %.1f, median %.1f" % (np.sum(w * s) / np.sum(w), s.std(ddof=1) / np.sqrt(len(s)), np.median(s)))
