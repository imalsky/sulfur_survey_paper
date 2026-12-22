import h5py,sys
f=h5py.File(sys.argv[1]);
f.visititems(lambda n,o: print(n,getattr(o,'shape',''),getattr(o,'dtype','')))
