import h5py, numpy as np, rfile
for a in [("H2O","1H2-16O","1H2-16O__POKAZATEL.R1e6_0.3-28mu.xsec.petitRADTRANS.h5"),("CH4","12C-1H4","12C-1H4__Hargreaves.R1e6_0.3-28mu.xsec.petitRADTRANS.h5")]:
    f=rfile.RF(rfile.url(*a)); h=h5py.File(f)
    for k in h: print(k,getattr(h[k],'shape',''),getattr(h[k],'dtype',''),getattr(h[k],'chunks',''),dict(h[k].attrs))
    print(h['p'][:],h['t'][:]); print(f.tot)
