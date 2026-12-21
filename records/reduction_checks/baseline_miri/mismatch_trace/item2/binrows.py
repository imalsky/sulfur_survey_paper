import sys, pathlib, csv, h5py, numpy as np
sys.argv=[sys.argv[0], sys.argv[1], sys.argv[2]]
exec(open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2/cmp.py').read().split("pw, pd_, pe")[0])
for n in names:
    c,d=depths(n); print(n, np.round(d,1).tolist())
