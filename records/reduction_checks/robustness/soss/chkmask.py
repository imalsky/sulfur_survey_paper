import numpy as np

import rb

for t in ["HAT-P-12b_SOSS", "WASP-39b_SOSS", "WASP-166b_SOSS", "WASP-96b_SOSS", "TOI-1130b_SOSS", "WASP-107b_SOSS"]:
    for o in ["order1", "order2"]:
        if t.startswith("WASP-166") and o == "order2":
            continue
        v = rb.load(t, o)
        m = v["mask"]
        err0 = v["err"] <= 0
        print(t, o, "masked pts", int(m.sum()), "of which err<=0", int((m & err0).sum()), "nonfinite flux",
              int((~np.isfinite(v["flux"])).sum()), "err<=0 unmasked", int((err0 & ~m).sum()),
              "whole-int masked", int(m.all(0).sum()))
