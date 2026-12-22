import h5py,sys
h=h5py.File(sys.argv[1]); h.visititems(lambda n,o: print(n,getattr(o,'shape','')))
