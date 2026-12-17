"""Report the Stagger node ExoTiC-LD takes as the truth star of each host, and the MPS-ATLAS set 1 cuboid around it.

usage: nodes.py LD_DIR CASES_TXT

ExoTiC-LD 3.2.1 picks the nearest Stagger node in scaled (M/H / 1.00, Teff / 607 K, log g / 1.54) (ld_grids.py
`get_stellar_data`), and fetches a node missing from LD_DIR from its server. Exit status 1 if any node file of
either grid is missing, so the caller stops before ExoTiC-LD would download it.
"""

import sys
from pathlib import Path

import numpy as np
from exotic_ld.ld_grids import StellarGrids

SCALE = np.array([1.00, 607.0, 1.54])  # ld_grids.py `_r_M_H`, `_r_Teff`, `_r_logg`
COOL_TEFF = 4600.0  # list every Stagger node cooler than this


def node_file(direc: str, grid: str, node: np.ndarray) -> Path:
    """Return the local file ExoTiC-LD reads for a node (ld_grids.py `_read_in_stellar_model`)."""
    mh = 0.0 if node[0] == 0 else node[0]
    return (
        Path(direc)
        / grid
        / f"MH{round(mh, 2)}"
        / f"teff{round(node[1])}"
        / f"logg{round(node[2], 1)}"
        / f"{grid}_spectra.dat"
    )


def main() -> None:
    """Print the nodes and distances per host."""
    direc = sys.argv[1]
    hosts = {}
    for ln in Path(sys.argv[2]).read_text().split("\n"):
        if ln.strip():
            f = ln.split()
            hosts[f[1]] = (float(f[3]), int(float(f[4])), float(f[5]))
    missing = []
    for host, (mh, teff, logg) in hosts.items():
        sg = StellarGrids(mh, teff, logg, "stagger", direc, "", "", "nearest", 0)
        dist, idx = sg._stellar_kd_tree.query(sg.x, k=1)
        node = sg._stellar_kd_tree.data[idx] * SCALE
        f = node_file(direc, "stagger", node)
        sys.stdout.write(
            f"{host}: star [M/H] {mh:+.2f} Teff {teff} logg {logg:.3f}; nearest Stagger node [M/H] {node[0]:+.1f} "
            f"Teff {node[1]:.0f} logg {node[2]:.1f} (dTeff {node[1] - teff:+.0f} K, dlogg {node[2] - logg:+.3f}, "
            f"d[M/H] {node[0] - mh:+.2f}; scaled distance {dist:.3f}); file on disk {f.exists()}\n"
        )
        if not f.exists():
            missing.append(str(f))
        mg = StellarGrids(mh, teff, logg, "mps1", direc, "", "", "trilinear", 0)
        cube = mg._get_surrounding_grid_cuboid()
        if cube is None:
            sys.stdout.write(f"  MPS-ATLAS set 1 does not bracket {host}\n")
            missing.append(f"mps1 cuboid of {host}")
            continue
        x0, x1, y0, y1, z0, z1 = np.array(cube) * np.repeat(SCALE, 2)
        corners = [np.array([a, b, c]) for a in (x0, x1) for b in (y0, y1) for c in (z0, z1)]
        absent = [str(node_file(direc, "mps1", c)) for c in corners if not node_file(direc, "mps1", c).exists()]
        sys.stdout.write(
            f"  MPS-ATLAS set 1 cuboid [M/H] {x0:+.2f}..{x1:+.2f} Teff {y0:.0f}..{y1:.0f} logg {z0:.1f}..{z1:.1f}; "
            f"corner files missing {len(absent)}\n"
        )
        missing += absent
    tree = StellarGrids(0.0, 5000, 4.5, "stagger", direc, "", "", "nearest", 0)._stellar_kd_tree.data * SCALE
    cool = tree[tree[:, 1] < COOL_TEFF]
    sys.stdout.write(
        f"Stagger grid: {len(tree)} nodes, Teff {tree[:, 1].min():.0f}-{tree[:, 1].max():.0f} K; nodes below "
        f"{COOL_TEFF:.0f} K at [M/H] 0: "
        + ", ".join(f"{t:.0f}/{g:.1f}" for m, t, g in cool if m == 0)
        + f"; largest log g below 4500 K at any [M/H]: {cool[cool[:, 1] < 4500, 2].max():.1f}\n"
    )
    if missing:
        sys.stdout.write("MISSING (ExoTiC-LD would download): " + "; ".join(missing) + "\n")
        sys.exit(1)
    sys.stdout.write("NODES_OK\n")


if __name__ == "__main__":
    main()
