from astropy.io import fits, ascii
import glob
R="/scratch/imalsky/crds_cache/references/jwst/nircam/"
for f in sorted(glob.glob(R+"*linearity*")+glob.glob(R+"*superbias*")+glob.glob(R+"*gain*")+glob.glob(R+"*satur*")):
    h=fits.open(f); p=h[0].header; print(f.split('/')[-1],p.get('DETECTOR'),p.get('SUBARRAY'),p.get('READPATT'),p.get('P_READPA'),[(x.name,x.shape) for x in h[1:] if hasattr(x,'shape')])
