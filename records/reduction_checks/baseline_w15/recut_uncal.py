"""Write the raw files of one detector again with the visit cut into files at other integrations.

usage: recut_uncal.py OUT_DIR N1,N2,... UNCAL [UNCAL ...]
N1,N2,... are the numbers of integrations in the new files; they must add up to the visit. The data, the times and
every header key are kept; only the cut and the keys that describe it change. It tests whether a reduction
depends on how the archive cut the visit.
"""

import pathlib
import sys

import numpy as np
from jwst import datamodels

out_dir, sizes, files = pathlib.Path(sys.argv[1]), [int(n) for n in sys.argv[2].split(",")], sorted(sys.argv[3:])
models = [datamodels.Level1bModel(f) for f in files]
data = np.concatenate([m.data for m in models])
times = np.concatenate([np.asarray(m.int_times) for m in models])
if sum(sizes) != data.shape[0] or data.shape[0] != models[0].meta.exposure.nints:
    raise SystemExit(
        f"sizes {sizes} do not add up to the {data.shape[0]} integrations read"
        f" (the visit has {models[0].meta.exposure.nints})"
    )
out_dir.mkdir(parents=True, exist_ok=True)
stem = pathlib.Path(files[0]).name.split("-seg")[0]
tail = pathlib.Path(files[0]).name.split("_", 3)[-1]  # e.g. nrs1_uncal.fits
start = 0
for number, size in enumerate(sizes, 1):
    new = models[0].copy()
    new.data = data[start : start + size]
    new.int_times = times[start : start + size]
    new.meta.exposure.integration_start = start + 1
    new.meta.exposure.integration_end = start + size
    new.meta.exposure.segment_number = number
    new.meta.exposure.segment_total = len(sizes)
    name = f"{stem}-seg{number:03d}_{tail}"
    new.meta.filename = name
    new.save(out_dir / name)
    print(f"{name}: integrations {start + 1}-{start + size}")
    start += size
