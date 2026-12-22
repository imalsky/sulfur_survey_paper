import glob
import h5py
import numpy as np
d = np.load('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/out/seg001.npz')
s = d['A_eu']
alln = np.isnan(s).all(0)
anyn = np.isnan(s).any(0)
nanc = np.where(alln)[0] + 738
part = np.where(anyn & np.logical_not(alln))[0] + 738
print(len(nanc), nanc[:10], nanc[-10:])
print('partial', len(part), part[:20])
h = h5py.File(glob.glob('/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F444W/nrcalong/Stage3/S3_*/ap5_bg15/*SpecData.h5')[0], 'r')
w = h['wave_1d'][:]
print('wave at nan cols', w[nanc[0] - 738], w[nanc[-1] - 738])
op = h['optspec'][:50]
print('prod NaN cols', np.isnan(op).all(0).sum())
