"""Download the ExoTiC-LD stellar grid and instrument throughput once (run under `timeout`)."""
import sys
from exotic_ld import StellarLimbDarkening

direc, grid, mh, teff, logg, mode = sys.argv[1:7]
sld = StellarLimbDarkening(M_H=float(mh), Teff=int(float(teff)), logg=float(logg), ld_model=grid,
                           ld_data_path=direc, verbose=1)
sld._read_sensitivity_data(mode)
print("PREFETCH_OK")
