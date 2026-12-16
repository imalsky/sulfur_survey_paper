"""Which model of each ExoTiC-LD grid each survey host star gets, and how far the star is from it.

usage: taskset -c 38 <eureka python> -E -s coverage.py   (writes coverage.csv; print goes to coverage.log)

ExoTiC-LD 3.2.1 picks models with a KD-tree on scaled (M/H / 1.0 dex, Teff / 607 K, logg / 1.54 dex)
(exotic_ld/ld_grids.py:36-41). Its default, and what Eureka! 1.4 uses (generate_LD.py:102-103 passes no
interpolate_type; ld_computation.py:77 defaults to "nearest"), is the single nearest node (ld_grids.py:57-84).
The "trilinear" option needs all 8 corners of a bounding cuboid within scaled distance 1; else it falls back to
the nearest node (ld_grids.py:86-102, 152-233). No stellar file is read here: the tree holds the node list.
"""

# ruff: noqa: T201 - a script: it reports by printing

import csv

import numpy as np
from exotic_ld.ld_grids import StellarGrids
from survey_setup import LD_DATA, OUT, stars

GRIDS = ["stagger", "kurucz", "mps1", "mps2"]
SCALE = np.array([1.00, 607.0, 1.54])  # ld_grids.py:36-38
REMOTE = "https://www.star.bris.ac.uk/exotic-ld-data"  # ld_computation.py:94


def _grid(name: str, mh: float, teff: int, logg: float) -> StellarGrids:
    return StellarGrids(mh, teff, logg, name, str(LD_DATA), REMOTE, "", "nearest", 0)


def _nodes(name: str) -> np.ndarray:
    return _grid(name, 0.0, 5000, 4.5)._stellar_kd_tree.data * SCALE


def main() -> None:
    """Write coverage.csv and print the node table."""
    rows = []
    for g in GRIDS:
        d = _nodes(g)
        dwarfs = d[d[:, 2] >= 4.0]
        print(
            f"{g}: {len(d)} nodes; M/H {d[:, 0].min():g} to {d[:, 0].max():g}; Teff {d[:, 1].min():g} to "
            f"{d[:, 1].max():g}; logg {d[:, 2].min():g} to {d[:, 2].max():g}; dwarf (logg >= 4) Teff "
            f"{dwarfs[:, 1].min():g} to {dwarfs[:, 1].max():g}, dwarf M/H {np.unique(dwarfs[:, 0]).round(2)}"
        )
    for planet, s in stars().items():
        teff = int(s.teff)  # StellarLimbDarkening casts Teff to int (ld_computation.py:85)
        for g in GRIDS:
            d = _nodes(g)
            sg = _grid(g, s.mh, teff, s.logg)
            dist, idx = sg._stellar_kd_tree.query(sg.x, k=1)
            node = sg._stellar_kd_tree.data[idx] * SCALE
            cube = sg._get_surrounding_grid_cuboid()
            mh_lo, mh_hi = d[:, 0].min(), d[:, 0].max()
            mh_out = max(mh_lo - s.mh, s.mh - mh_hi, 0.0)
            # Teff-logg coverage: the same cuboid search on the grid's M/H level nearest the star (Stagger's
            # levels are 1 dex apart, so a corner one level away is beyond the search radius of 1).
            levels = np.unique(d[:, 0])
            mh_level = float(levels[np.argmin(np.abs(levels - s.mh))])
            cube_tl = _grid(g, mh_level, teff, s.logg)._get_surrounding_grid_cuboid()
            corners = (
                ""
                if cube is None
                else "Teff {:g}-{:g}, logg {:g}-{:g}, M/H {:g}-{:g}".format(
                    *(np.array(cube).reshape(3, 2) * SCALE[:, None])[[1, 2, 0]].ravel()
                )
            )
            rows.append(
                {
                    "planet": planet,
                    "grid": g,
                    "teff": s.teff,
                    "logg": s.logg,
                    "mh": s.mh,
                    "node_teff": round(node[1]),
                    "node_logg": round(node[2], 2),
                    "node_mh": round(node[0], 2),
                    "d_teff": round(node[1] - teff),
                    "d_logg": round(node[2] - s.logg, 3),
                    "d_mh": round(node[0] - s.mh, 3),
                    "scaled_distance": round(float(dist), 3),
                    "far_warning": bool(dist > 1.0),
                    "inside_teff_logg": cube_tl is not None,
                    "mh_outside_by": round(mh_out, 3),
                    "trilinear_cuboid": corners or "none: falls back to nearest",
                }
            )
    with (OUT / "coverage.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("\nnearest node used by Eureka!, offsets node - star:")
    for r in rows:
        flag = []
        if not r["inside_teff_logg"]:
            flag.append("OUTSIDE Teff-logg")
        if r["mh_outside_by"] > 0:
            flag.append(f"M/H outside by {r['mh_outside_by']}")
        print(
            f"{r['planet']:11s} {r['grid']:8s} star {r['teff']:6.0f} {r['logg']:5.2f} {r['mh']:+5.2f} -> node "
            f"{r['node_teff']:5d} {r['node_logg']:4.2f} {r['node_mh']:+5.2f}  dT {r['d_teff']:+5d} "
            f"dlogg {r['d_logg']:+6.3f} dMH {r['d_mh']:+5.2f} scaled {r['scaled_distance']:.3f}  "
            f"trilinear: {r['trilinear_cuboid']}  {'; '.join(flag)}"
        )


if __name__ == "__main__":
    main()
