import sys

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work")
import numpy as np
import xarray as xr

import lcs

o = lcs.build("optspec")
s = lcs.build("stdspec")
d4 = xr.open_dataset(lcs.S4PUB)
print("ncol", o["ncol"])
for i in range(25):
    a = d4.data.values[i]
    b = o["flux"][i]
    r = b / a
    print(f"{o['wave'][i]:.3f} ratio med {np.median(r):.6f} rms(ppm) {np.std(r / np.median(r)) * 1e6:.1f}  "
          f"s4mask {d4.mask.values[i].sum()} mymask {o['mask'][i].sum()}")
# transient lead: 10-integration means after the production cut of 6, against the last 200 integrations
for k, L in (("opt", o), ("std", s)):
    for i in [0, 1, 2, 10, 20]:
        f = L["flux"][i] / np.median(L["flux"][i][-200:])
        m0, m1, m2, m3 = f[0:6].mean(), f[6:16].mean(), f[16:26].mean(), f[26:36].mean()
        print(k, f"{L['wave'][i]:.2f}", f"ints0-5 {1e6 * (m0 - 1):.0f} 6-15 {1e6 * (m1 - 1):.0f} "
              f"16-25 {1e6 * (m2 - 1):.0f} 26-35 {1e6 * (m3 - 1):.0f} ppm")
# per-integration std/opt ratio in the bluest bins, first 40 integrations
for i in [0, 1]:
    r = s["flux"][i] / o["flux"][i]
    r = r / np.median(r[-200:])
    print("std/opt", f"{o['wave'][i]:.2f}", np.round((r[:40] - 1) * 1e6).astype(int).tolist())
