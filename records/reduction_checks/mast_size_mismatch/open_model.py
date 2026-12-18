"""Open an uncal file with jwst datamodels, read all of SCI and ZEROFRAME, and print simple data checks: shape, the
first and last integration numbers, the count of all-zero integrations and groups, and the median per integration.
"""

import sys

import numpy as np
from jwst import datamodels

with datamodels.open(sys.argv[1]) as m:
    print(type(m).__name__, "data", m.data.shape, m.data.dtype, "zeroframe", m.zeroframe.shape)
    print(
        "exposure",
        m.meta.exposure.integration_start,
        m.meta.exposure.integration_end,
        "segment",
        m.meta.exposure.segment_number,
        "n int_times",
        len(m.int_times),
    )
    d = np.asarray(m.data)
    zero_groups = int(np.sum(np.all(d == 0, axis=(2, 3))))
    zero_ints = int(np.sum(np.all(d == 0, axis=(1, 2, 3))))
    med = np.median(d[:, -1], axis=(1, 2))
    print("all-zero groups", zero_groups, "all-zero integrations", zero_ints)
    print("last-group median per integration: min", med.min(), "max", med.max(), "first 5", med[:5], "last 5", med[-5:])
    print("zeroframe all-zero frames", int(np.sum(np.all(np.asarray(m.zeroframe) == 0, axis=(1, 2)))))
