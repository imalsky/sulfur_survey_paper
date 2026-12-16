"""List the columns and metadata of a Stage 5 light-curve table and the datasets of a Stage 5 sample file."""

import numpy as np, glob, pandas as pd
from astropy.io import ascii

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/"
f = glob.glob(R + "nrs1/Stage5/*/*/*Table_Save_ch05.txt")[0]
t = ascii.read(f, format="ecsv")
print(t.colnames, len(t))
print(t[:3])
print(t.meta if hasattr(t, "meta") else "")
import h5py

h = glob.glob(R + "nrs1/Stage5/*/*/S5_emcee_samples_ch05.h5")[0]
with h5py.File(h) as F:

    def p(n, o):
        """Print the name and the object of one item of the file."""
        print(n, o)

    F.visititems(p)
