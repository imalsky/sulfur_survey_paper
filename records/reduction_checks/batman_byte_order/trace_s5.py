"""Run Eureka! 1.4 Stage 5 on a real white-light fit up to the first batman.TransitModel call; print dtypes there.

usage: trace_s5.py ECF_DIR   (Eureka! Python -E -s -I; ECF_DIR holds S5_wasp39b_nrs1.ecf and S5_fit_par.epf, whose
topdir and inputdir name a Stage 4 output of WASP-39b NRS1; writes trace_s5.log to stdout)
"""

import sys, numpy as np, batman
import eureka.S5_lightcurve_fitting.s5_fit as s5
import eureka.S5_lightcurve_fitting.models.Model as Mod


class Stop(BaseException):
    """Raised at the first batman call, to end the run there."""

    pass


orig = batman.TransitModel


class Spy(orig):
    """batman.TransitModel that prints the dtype of its time array and stops."""

    def __init__(self, params, t, *a, **k):
        tt = np.asarray(t)
        print(
            "batman.TransitModel called: type(t) =",
            type(t).__name__,
            "| dtype =",
            tt.dtype,
            "| byteorder =",
            tt.dtype.byteorder,
            "| isnative =",
            tt.dtype.isnative,
            "| len =",
            tt.size,
            flush=True,
        )
        print("  params.t0 =", params.t0, " t range =", float(tt.min()), float(tt.max()), flush=True)
        raise Stop


batman.TransitModel = Spy

# dtype of the time array at the entry of fit_channel (Eureka's own function)
orig_fc = s5.fit_channel


def fc(meta, time, *a, **k):
    """Eureka!'s fit_channel, printing the dtype of the time array it receives."""
    print("fit_channel entry: type(time) =", type(time).__name__, "| dtype =", np.asarray(time).dtype, flush=True)
    return orig_fc(meta, time, *a, **k)


s5.fit_channel = fc

# dtype of lc.time.values as loaded by astraeus readXR
import astraeus.xarrayIO as xrio

orig_rx = xrio.readXR


def rx(fn, *a, **k):
    """Call astraeus readXR, printing the dtype of the time it loads."""
    ds = orig_rx(fn, *a, **k)
    if ds is not None and "time" in ds:
        print("readXR", fn.split("/")[-1], ": ds.time.values.dtype =", ds.time.values.dtype, flush=True)
    return ds


xrio.readXR = rx
s5.xrio.readXR = rx

try:
    s5.fitlc("wasp39b_nrs1", ecf_path=sys.argv[1] + "/")
except Stop:
    print("stopped at first batman call (no fit run)")
