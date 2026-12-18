"""Limb-darkening grid coverage of WASP-80 as the driver runs it (reduce.py LD_GRID, prefetch_ld.py, targets.toml).

usage: ld_check.py PAPER_DIR    (prints the log)
Reads the grid name from reduce.py and the star's numbers from targets.toml, asks ExoTiC-LD for the trilinear cuboid
the driver's guard needs (prefetch_ld.py), lists its 8 nodes and whether each is on disk, and builds the interpolated
model as prefetch_ld.py does.
"""

import re
import sys
import tomllib
from pathlib import Path

from exotic_ld.ld_grids import StellarGrids

PAPER = Path(sys.argv[1])
DRV = PAPER / "code/reduction_pipeline"
grid = re.search(r'^LD_GRID = "(\w+)"', (DRV / "reduce.py").read_text(), re.M).group(1)
cfg = tomllib.loads((DRV / "targets.toml").read_text())
direc = PAPER / cfg["defaults"]["exotic_ld_direc"]
print(f"reduce.py LD_GRID = {grid}; ExoTiC-LD data folder {direc.relative_to(PAPER)}")
for tgt in ["WASP-80b_F322W2", "WASP-80b_F444W", "WASP-80b_MIRI_LRS"]:
    s = cfg[tgt]
    mh, teff, logg = float(s["feh"]), int(float(s["teff"])), float(s["logg"])
    sg = StellarGrids(mh, teff, logg, grid, str(direc), "", "", "trilinear", 1)
    cub = sg._get_surrounding_grid_cuboid()
    print(f"{tgt}: M_H {mh}, Teff {teff}, logg {logg}")
    if cub is None:
        print("  NOT bracketed: the driver refuses this host")
        continue
    x0, x1, y0, y1, z0, z1 = cub  # scaled by ExoTiC-LD's _r_M_H, _r_Teff, _r_logg
    mhs = (round(x0 * sg._r_M_H, 3), round(x1 * sg._r_M_H, 3))
    tes = (int(round(y0 * sg._r_Teff)), int(round(y1 * sg._r_Teff)))
    lgs = (round(z0 * sg._r_logg, 3), round(z1 * sg._r_logg, 3))
    nodes = sorted({(m, t, g) for m in mhs for t in tes for g in lgs})
    for m, t, g in nodes:
        f = direc / grid / f"MH{m:g}" / f"teff{t}" / f"logg{g:g}"
        print(f"  node M_H {m:+.2f} Teff {t} logg {g:.1f}: on disk {f.exists()}")
    near = min(
        nodes,
        key=lambda n: (abs(n[1] - teff) / 100) ** 2 + (abs(n[2] - logg) / 0.1) ** 2 + (abs(n[0] - mh) / 0.05) ** 2,
    )
    print(
        f"  bracket Teff {min(n[1] for n in nodes)}-{max(n[1] for n in nodes)}, logg "
        f"{min(n[2] for n in nodes)}-{max(n[2] for n in nodes)}, "
        f"M_H {min(n[0] for n in nodes)}-{max(n[0] for n in nodes)}; "
        f"nearest node {near}: dTeff {near[1] - teff:+d} K, dlogg {near[2] - logg:+.3f}, dM_H {near[0] - mh:+.3f}"
    )
    w, mus, inten = sg.get_stellar_data()
    print(f"  trilinear model built: {len(w)} wavelength rows, {len(mus)} angles")
