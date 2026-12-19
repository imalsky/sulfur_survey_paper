"""Write inject_uncal.py's trace table from an exoTEDRF SOSS centroids file.

usage: soss_trace_rows.py CENTROIDS_CSV OUT_CSV

exoTEDRF's TracingStep writes columns xpos, "ypos o1", "ypos o2", "ypos o3" (detector column and the centroid row
of each order, NaN off the array). The table has columns x, order1, order2, order3; inject_uncal.py injects the
orders named by --detector and keeps every listed trace out of the reference rows.
"""

import sys

import pandas as pd

ORDERS = (1, 2, 3)


def main() -> None:
    """Rename the columns and write the table."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    d = pd.read_csv(sys.argv[1], comment="#")
    names = {"xpos": "x", **{f"ypos o{k}": f"order{k}" for k in ORDERS}}
    if set(d.columns) != set(names):
        raise ValueError(f"{sys.argv[1]} has columns {list(d.columns)}, not exoTEDRF's {list(names)}")
    out = d.rename(columns=names)[list(names.values())]
    out["x"] = out["x"].astype(int)
    out.to_csv(sys.argv[2], index=False, float_format="%.3f")
    print(f"wrote {sys.argv[2]}: {len(out)} columns; rows with a centroid: "
          + ", ".join(f"order{k} {out[f'order{k}'].notna().sum()}" for k in ORDERS))


if __name__ == "__main__":
    main()
