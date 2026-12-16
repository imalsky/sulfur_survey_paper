"""Continue a certified column past its certificate (count_min 8000) at its own theta; save the result.

usage: cont.py ARM DRAW   (ARM cold or near; columns from scratch/ml_start/out/main/res)
"""

import sys
import time

sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/ml_start")
import numpy as np

import common as K

K.SPEC = "scratch/two_state/wasp39b_cont.yaml"
arm, d = sys.argv[1], int(sys.argv[2])
src = np.load(f"{K.ROOT}out/main/res/{arm}_{d:03d}.npz")
th = np.load(f"{K.ROOT}out/main/test.npz")["theta"][d][:8]
spec, pipe = K.build()
S = K.Solver(pipe)
t0 = time.time()
y, st = S.warm(th, src["y"], K.refs_of(th)[0])
out = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/two_state/out"
np.savez(f"{out}/{arm}_{d:03d}.npz", y=y, stats=st, y_start=src["y"], sec=time.time() - t0)
print(arm, d, "accepts %d cert %d longdy %.3g reason %d t %.3g s, %.0f s wall" % (*st[:4], st[4], time.time() - t0))
