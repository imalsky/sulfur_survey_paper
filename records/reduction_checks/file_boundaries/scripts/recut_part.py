"""Cut one or more raw files of part of a visit into files at other integrations (recut_uncal.py without the
whole-visit check; integration numbers keep the original start).

usage: recut_part.py OUT_DIR N1,N2,... UNCAL [UNCAL ...]
"""

import pathlib
import sys

import numpy as np
from jwst import datamodels

out_dir, sizes, files = pathlib.Path(sys.argv[1]), [int(n) for n in sys.argv[2].split(",")], sorted(sys.argv[3:])
models = [datamodels.Level1bModel(f) for f in files]
data = np.concatenate([m.data for m in models])
times = np.concatenate([np.asarray(m.int_times) for m in models])
if sum(sizes) != data.shape[0]:
    raise SystemExit(f"sizes {sizes} do not add up to the {data.shape[0]} integrations read")
first = models[0].meta.exposure.integration_start
out_dir.mkdir(parents=True, exist_ok=True)
stem = pathlib.Path(files[0]).name.split("-seg")[0]
tail = pathlib.Path(files[0]).name.split("_", 3)[-1]
start = 0
for number, size in enumerate(sizes, 1):
    new = models[0].copy()
    new.data = data[start : start + size]
    new.int_times = times[start : start + size]
    new.meta.exposure.integration_start = first + start
    new.meta.exposure.integration_end = first + start + size - 1
    new.meta.exposure.segment_number = number
    new.meta.exposure.segment_total = len(sizes)
    name = f"{stem}-seg{number:03d}_{tail}"
    new.meta.filename = name
    new.save(out_dir / name)
    print(f"{name}: integrations {first + start}-{first + start + size - 1}")
    start += size
