"""Debug a failure of the least-squares fit of `a4.py` on one channel, printing where NaN values appear.

Reuses the functions of `a4.py` by executing its source.
"""

import numpy as np, glob, pandas as pd

exec(open("a4.py").read().split("rows = []")[0])
d = R + "nrs1"
ld = np.load(A + "ld_nrs1.npy")
w = pd.read_csv(glob.glob(d + "/Stage5/*/*/S5_emcee_fitparams_white.csv")[0]).set_index("Parameter")["50th"]
t = ascii.read(glob.glob(d + "/Stage5/*/*/*Table_Save_ch00.txt")[0], format="ecsv")
time = np.array(t["time"])
y = np.array(t["lcdata"])
e = np.array(t["lcerr"])
print(time.dtype, y.dtype, e.dtype, ld.dtype)
m = bm(time, 0.1103, w["t0"], w["a"], w["inc"], ld[0])
print(np.isnan(m).sum())
print(np.isnan((y - m * (1.003)) / e).sum())
ok = np.isfinite(y) & np.isfinite(e)
print(ok.sum())
r = (y - bm(time[ok], 0.1103, w["t0"], w["a"], w["inc"], ld[0]) * (1.003 + 0 * time[ok])) / e[ok]
print(np.isnan(r).sum())
try:
    print(fit(time[ok], y[ok], e[ok], 0.1103, w["t0"], w["a"], w["inc"], ld[0]))
except Exception as ex:
    print(ex)
print(fit.__code__.co_varnames)
tt = time[ok]
x = np.array([0.1103, 1.003, 0.0])
mm = bm(tt, x[0], w["t0"], w["a"], w["inc"], ld[0])
print(np.isnan(mm).sum())
x = np.array([0.1103, 1.003, 0.0])
print(np.isnan(x[1] + x[2] * tt).sum(), x[1] + x[2] * tt[:2], tt[:2])


def fit2(t, y, e, rp0, t0, a, inc, u):
    """Return the residual function of the fit in `a4.py`, printing the NaN counts at each call."""

    def res(x):
        r = (y - bm(t, x[0], t0, a, inc, u) * (x[1] + x[2] * t)) / e
        print(np.isnan(r).sum(), x, np.isnan(bm(t, x[0], t0, a, inc, u)).sum())
        return r

    return res


r = fit2(tt, y[ok], e[ok], 0.1103, w["t0"], w["a"], w["inc"], ld[0])
r([0.1103, 1.003, 0.0])
print(type(w["t0"]), w["t0"])
rr = r(np.array([0.1103, 1.003, 0.0]))
print(np.isfinite(rr).all(), np.abs(rr).max(), e[ok].min(), (y[ok]).min())
s = least_squares(r, [0.1103, 1.003, 0.0], x_scale=[1e-3, 1e-3, 1e-3])
print(s.x)
