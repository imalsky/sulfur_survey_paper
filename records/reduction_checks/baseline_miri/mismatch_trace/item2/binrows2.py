import sys, pathlib, csv, h5py, numpy as np
sys.argv=[sys.argv[0], sys.argv[1], sys.argv[2]]
exec(open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2/cmp.py').read().split("pw, pd_, pe")[0])
chs=[int(x) for x in sys.argv[3:]] if len(sys.argv)>3 else list(range(28))
print("setup".ljust(24)+" ".join(f"{c:7.3f}" for c in depths(names[0])[0]))
for n in names:
    c,d=depths(n); print(n.ljust(24)+" ".join(f"{x:7.0f}" for x in d))
