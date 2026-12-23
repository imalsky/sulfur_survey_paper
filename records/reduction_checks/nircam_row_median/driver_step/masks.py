import h5py,glob,numpy as np
R='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/'
for f in sorted(glob.glob(R+'*_F[34]*/nrcalong/Stage3/S3_*/ap*/*SpecData.h5')):
    with h5py.File(f) as h:
        m=h['optmask'][()]!=0; print(f.split('/')[-6] if 0 else f[len(R):].split('/')[0],m.shape,'max fraction of columns masked in one integration %.4f'%m.reshape(len(m),-1).mean(1).max())
