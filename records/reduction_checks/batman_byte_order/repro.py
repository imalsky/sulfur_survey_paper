"""batman with a big-endian ('>f8', FITS and HDF5 byte order) time array, against the same times in native order.

usage: repro.py   (Eureka! Python -E -s -I; writes repro.log to stdout)
"""

import batman
import numpy as np

print("batman", batman.__version__, "numpy", np.__version__)
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.1, 4.05529, 0.1457, 11.39, 87.32, 0.0, 90.0
p.limb_dark, p.u = "quadratic", [0.2, 0.2]
t_le = np.linspace(-0.2, 0.4, 2000).astype("<f8")
t_be = t_le.astype(">f8")
print(t_le.dtype, t_be.dtype, "values equal:", np.array_equal(t_le, t_be))


def lc(t):
    """The transit light curve at times `t` (days)."""
    return batman.TransitModel(p, t).light_curve(p)


a = lc(t_le)
b = lc(t_be)
print("LE min flux", a.min(), " BE min flux", b.min())
print("max |BE-LE| =", np.abs(a - b).max(), "(ppm:", 1e6 * np.abs(a - b).max(), ")")
# arithmetic with a python float: dtype of the result
off = 59790.0
tb = (np.linspace(0, 1, 5) + 59790.0).astype(">f8")
print("(>f8 array - python float).dtype =", (tb - off).dtype, "| minus np.float64:", (tb - np.float64(off)).dtype)
print(
    "np.ma.masked_array(>f8).dtype =",
    np.ma.masked_array(tb).dtype,
    "| np.ma.masked_where:",
    np.ma.masked_where(np.zeros(5, bool), tb).dtype,
)
print(
    "np.asarray(dtype=float64) of >f8:",
    np.asarray(tb, dtype=np.float64).dtype,
    "| astype('<f8') ",
    tb.astype("<f8").dtype,
)
