"""Refit a subset of WASP-96b order-1 channels with the published geometry fixed, to test whether our white-fit
orbit causes the depth excess redward of 1.7 um against Radica et al. 2026.

usage: geometry_test.py STEP ORDER
Fits every STEP-th channel, above 1.0 um in order 1; 1000 steps, 300 burn, 4 processes.
Published geometry (Zenodo 17065171 R300 header): T0 59751.3247 BMJD, a/R* 8.989022994, i 85.34301656 deg.
Prints, per channel, our main-fit depth, the refit depth and the published depth, and the windowed medians.
"""

import json
import sys

import numpy as np
import pandas as pd

import compare
import pilot

VISIT, GRID = "w96b", "r26"
WMIN = {1: 1.0, 2: 0.0}  # order 1 below 1.0 um was not in question
WINDOWS = {1: ((1.0, 1.7), (1.7, 2.9)), 2: ((0.6, 0.75), (0.75, 0.9))}
T0_BMJD, A_RS, INC = 59751.3247, 8.989022994, 85.34301656


def main() -> None:
    """Refit the chosen channels with the published geometry fixed and print the depth differences by window."""
    step, ORDER = int(sys.argv[1]), int(sys.argv[2])
    TAG = f"r26_o{ORDER}_radgeom"
    pub = pd.read_csv(pilot.PUB / f"{VISIT}_{GRID}_o{ORDER}.csv")
    wave = 0.5 * (pub.wave_low + pub.wave_hig).to_numpy()
    chans = [int(c) for c in np.flatnonzero(wave > WMIN[ORDER])[::step]]
    o = json.loads((pilot.DATA / VISIT / f"orbit_o{ORDER}.json").read_text())
    fit = dict(
        orbit_ptype="'fixed'",
        time_offset=o["time_offset"],
        t0_rel=T0_BMJD - o["time_offset"],
        t0_lo=0,
        t0_hi=10,
        inc_value=INC,
        inc_lo=0,
        inc_hi=90,
        a_value=A_RS,
        a_lo=1,
        a_hi=100,
        rp_start=o["rp"],
    )
    nch = len(pub)
    cmds = []
    for k in range(len(pilot.CPUS)):
        mine = chans[k :: len(pilot.CPUS)]
        skip = [c for c in range(nch) if c not in mine]
        ecf_dir = pilot.render_s5(VISIT, GRID, ORDER, f"{TAG}/chunk{k:02d}", skip, fit, 1000, 300)
        cmds.append(
            [sys.executable, "-E", "-s", str(pilot.HERE / "pilot.py"), "s5chunk", str(ecf_dir), VISIT, str(2000 + k)]
        )
    pilot.launch(cmds, pilot.DATA / VISIT / "logs", f"s5_{TAG}")
    ref = compare.ours(VISIT, TAG, None).set_index("ch")
    main_fit = pd.read_csv(pilot.HERE / "spectra" / f"{VISIT}_{GRID}_o{ORDER}.csv")
    t = pd.DataFrame(
        {
            "wave": wave[chans],
            "depth_main": main_fit.depth_ppm_ours.to_numpy()[chans],
            "depth_pubgeom": (ref.loc[chans, "rp"] ** 2 * 1e6).to_numpy(),
            "depth_published": pub.depth_ppm.to_numpy()[chans],
        }
    )
    t["pubgeom_minus_main"] = t.depth_pubgeom - t.depth_main
    t["main_minus_pub"] = t.depth_main - t.depth_published
    t["pubgeom_minus_pub"] = t.depth_pubgeom - t.depth_published
    t.to_csv(pilot.HERE / "results" / f"w96b_geometry_test_o{ORDER}.csv", index=False)
    for a, b in WINDOWS[ORDER]:
        s = t[(t.wave >= a) & (t.wave < b)]
        print(
            f"{a}-{b} um, n={len(s)}: median (pubgeom - main) {s.pubgeom_minus_main.median():+.0f} ppm; "
            f"median (main - published) {s.main_minus_pub.median():+.0f}; (pubgeom - published) "
            f"{s.pubgeom_minus_pub.median():+.0f}"
        )


if __name__ == "__main__":
    main()
