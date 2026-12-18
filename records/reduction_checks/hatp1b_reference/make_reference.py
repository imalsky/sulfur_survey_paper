"""Write the HAT-P-1b G395H pass-bar references from the Eureka! columns of Ashtari et al. (AJ 172, 275), Figure 2.

usage: make_reference.py MRT_TABLE OUT_DIR

The journal's machine-readable table (dbf2.txt) gives depth and its lower and upper errors in ppm on 106 channels.
Channels below the NRS1/NRS2 gap (3.706-3.833 um) go to NRS1, the rest to NRS2, in the survey's rp/rs format.
"""

import pathlib
import sys

import numpy as np
import pandas as pd
from astropy.table import Table

GAP_UM = 3.77  # inside the detector gap the table leaves empty, 3.706-3.833 um
PPM = 1e-6

table, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
t = Table.read(table, format="ascii.cds")
depth = np.asarray(t["EurTD"], dtype=np.float64) * PPM
rp = np.sqrt(depth)
frame = pd.DataFrame(
    {
        "wave": t["lambda"],
        "wave_low": t["lambda"] - t["dlambda"],
        "wave_hig": t["lambda"] + t["dlambda"],
        "rp/rs": rp,
        "rp/rs_err_low": np.asarray(t["e_EurTD"], dtype=np.float64) * PPM / (2 * rp),
        "rp/rs_err_hih": np.asarray(t["E_EurTD"], dtype=np.float64) * PPM / (2 * rp),
    }
)
for name, part in (("NRS1", frame[frame.wave < GAP_UM]), ("NRS2", frame[frame.wave > GAP_UM])):
    part.reset_index(drop=True).to_csv(out / f"G395H_{name}_Ashtari.csv")
    print(f"{name}: {len(part)} bins, {part.wave_low.min():.3f}-{part.wave_hig.max():.3f} um")
