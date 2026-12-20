"""HD189733b_F444W: one white-light or channel fit rendered exactly as the driver renders it, with a chosen chain.

usage (Eureka! Python, -E -s):
  trial_fit.py white NSTEPS        render the kept (ramp) white-light fit with NSTEPS steps
  trial_fit.py channel NSTEPS CH   render science channel CH with the orbit and ramp rate of the 6000-step ramp fit
Prints the control-file folder; run it with `reduce.py s5chunk <folder> hd189733b_f444w_nrcalong 1234` (the
white-light seed; channel processes use 1000 + chunk). Output goes to nrcalong/Stage5_<tag> in the target folder:
move it out after reading, since white_fit.py and compare.py read only their own folders.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "code" / "reduction_pipeline"))
from reduce import load_settings, render_s5, topdir_of  # noqa: E402
from white_fit import FITS, read_white, white_start  # noqa: E402

T = "HD189733b_F444W"
kind, nsteps = sys.argv[1], int(sys.argv[2])
s = dict(load_settings(T, "nrcalong"), nsteps=nsteps)
top = topdir_of(T)
fit, sizes = white_start(s, top)
nch = len(np.atleast_2d(np.loadtxt(top / "nrcalong" / "bins_sci.txt")))
if kind == "white":
    print(
        render_s5(
            s, top, "sci", f"white_ramp_trial{nsteps}", list(range(nch)), dict(fit, ramp=FITS["white_ramp"]), sizes
        )
    )
else:
    ch = int(sys.argv[3])
    o, _ = read_white(dict(s, nsteps=6000), top, fit, "white_ramp")  # the kept fit of the driver run
    chan = {
        "ramp": {"r1": o["estimates"]["r1"]["median"], "free": False},
        "orbit_ptype": "'fixed'",
        "time_offset": o["time_offset"],
        "t0_rel": o["t0_bmjd"] - o["time_offset"],
        "t0_lo": 0,
        "t0_hi": 10,
        "inc_value": o["inc"],
        "inc_lo": 0,
        "inc_hi": 90,
        "a_value": o["a_rs"],
        "a_lo": 1,
        "a_hi": 100,
        "rp_start": o["rp"],
    }  # as reduce.channel_fit builds it from orbit.json
    print(render_s5(s, top, "sci", f"channel{ch}_trial{nsteps}", [c for c in range(nch) if c != ch], chan, []))
