import glob, sys, numpy as np, h5py
from astropy.io import fits
Z,S2=sys.argv[1:3]
np.set_printoptions(linewidth=200,precision=5,suppress=True)
for f in (glob.glob(Z+'/Ext*/*calints.fits')[0],sorted(glob.glob(S2+'/*seg001*calints.fits'))[0]):
    with fits.open(f) as h:
        h.info(); 
        if 'WAVELENGTH' in h: print(h['WAVELENGTH'].data[::20,36])
        if 'INT_TIMES' in h: print(h['INT_TIMES'].columns.names, h['INT_TIMES'].data[:2]); 
        print(h[0].header.get('NINTS'),h[0].header['DATE-BEG'],h[1].header.get('SLTSTRT1'),h[1].header.get('SRCXPOS'))
for n in('Eureka!','SPARTA','Tiberius'):
    f=glob.glob(Z+f'/Figure2*/spectra/{n}*')[0]
    with h5py.File(f) as h:
        print(n,list(h)); [print(k,np.array(h[k]).ravel()) for k in h]
    f=glob.glob(Z+f'/Figure1*/{n}_reduction*')[0]
    with h5py.File(f) as h:
        t=h['time'][:]; print('time',t[:3],t[-1],np.diff(t)[:3]*86400)
        if 'f_0000' in h: print([round(float(h[f'w_{i:04d}'][()]),3) for i in range(28)],[float(h[f'we_{i:04d}'][()]) for i in(0,1)],[np.nanmedian(h[f'f_{i:04d}'][:]) for i in range(0,28,3)],[np.isnan(h[f'f_{i:04d}'][:]).sum() for i in range(28)])
        else: print(h['central_wavelength'][:],h['bin_half_width'][:],np.nanmedian(h['wb_flux'][:],1)[:4],np.nanmedian(h['wb_flux_error'][:],1)[::5])
