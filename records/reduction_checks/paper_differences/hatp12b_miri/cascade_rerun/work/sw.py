from astropy.io import fits
for n in ('0006','0009'):
        h=fits.open(f'/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_specwcs_{n}.fits'); print(n,{k:h[0].header.get(k) for k in ('DATE','USEAFTER','DESCRIP','PEDIGREE','IMXSLTL','IMYSLTL','AUTHOR')},len(h[1].data)); d=h[1].data; print(d.dtype.names)
        print('\n'.join(str(x) for x in h[0].header['HISTORY'])[:2500])
