"""CSV for shift.py from a depths table: the measured order-1 change inside the bins that enter a fit. usage: changes.py DEPTHS.csv OUT.csv [FACTOR [WL_MAX [DEPTH_RATIO]]]"""
import sys
import numpy as np, pandas as pd
q = pd.read_csv(sys.argv[1]); f = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
top = float(sys.argv[4]) if len(sys.argv) > 4 else 2.75
q = q[(q.wl_lo > 1.0175) & (q.wl_hi < top)]
pd.DataFrame({"group": "NIRISS", "wl_lo": q.wl_lo, "wl_hi": q.wl_hi, "dppm": f * q.d, "escale": q.two_err / q.one_err}).to_csv(sys.argv[2], index=False)
print(len(q), "bins, factor", f, "mean error factor %.4f" % (q.two_err / q.one_err).mean())
