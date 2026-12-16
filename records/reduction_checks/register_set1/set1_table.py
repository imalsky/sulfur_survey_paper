"""Table of register test set 1: each one-setting rerun of a visit against the base rerun.

usage: set1_table.py SET_DIR PLANET [VARIANT ...]
SET_DIR holds one folder per variant, each with data/inhouse_reductions/PLANET. For each variant and detector the
table gives the largest relative change of the Stage 3 optimal spectra (0 means the setting never acted before
Stage 4), the change of the science bins in ppm and in units of the bin error, and the pass bar.
"""

import json
import pathlib
import sys

import numpy as np
import pandas as pd
import xarray as xr

set_dir, planet = pathlib.Path(sys.argv[1]), sys.argv[2]
PPM = 1e6


def planet_dir(variant):
    """Return the planet's reduction folder inside one variant's folder."""
    return set_dir / variant / "data" / "inhouse_reductions" / planet


def stage3(variant, det):
    """Read the Stage 3 optimal spectra and their mask for one variant and detector."""
    files = sorted((planet_dir(variant) / det / "Stage3").glob("S3_*/ap*/*SpecData.h5"))
    with xr.open_dataset(files[-1], engine="h5netcdf") as ds:
        return ds["optspec"].to_numpy(), ds["optmask"].to_numpy().astype(bool)


def science(variant):
    """Read each science-bin csv of one variant as depth (ppm) and depth error (ppm)."""
    out = {}
    for f in sorted((planet_dir(variant) / "spectrum").glob("*.csv")):
        t = pd.read_csv(f)
        rp = t["rp/rs"].to_numpy()
        err = 0.5 * (t["rp/rs_err_low"].to_numpy() + t["rp/rs_err_hih"].to_numpy())
        out[f.stem] = (rp**2 * PPM, 2.0 * rp * err * PPM)
    return out


variants = sys.argv[3:] or sorted(p.name for p in set_dir.iterdir() if (p / "DONE").exists() and p.name != "base")
base_sci = science("base")
print(
    f"{'variant':10s} {'det':5s} {'S3 max rel':>11s} {'S3 mask diff':>12s}  "
    "science bins: median, max |d| ppm; max |d|/err; pass"
)
for v in variants:
    sci = science(v)
    bar = json.loads((planet_dir(v) / "compare.json").read_text())
    for det in ("nrs1", "nrs2"):
        b, bm = stage3("base", det)
        n, nm = stage3(v, det)
        if b.shape != n.shape:
            s3 = f"{'shape differs':>11s} {'':>12s}"
        else:
            both = np.logical_not(bm | nm)
            rel = np.nanmax(np.abs(n[both] - b[both])) / np.nanmedian(b[both])
            s3 = f"{rel:11.2e} {int((bm != nm).sum()):12d}"
        key = [k for k in sci if det in k.lower()]
        d = np.concatenate([sci[k][0] - base_sci[k][0] for k in key])
        e = np.concatenate([base_sci[k][1] for k in key])
        print(
            f"{v:10s} {det:5s} {s3}  {np.median(np.abs(d)):6.1f} {np.abs(d).max():6.1f} {np.abs(d / e).max():5.2f}  "
            f"{bar['pass_all']}"
        )
