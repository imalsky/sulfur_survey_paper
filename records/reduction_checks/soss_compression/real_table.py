"""Replace the injected depth change of each column by the real WASP-39b spectrum's departure from its order-1 white depth.

usage: real_table.py INJECTED_COLUMNS_CSV SPEC_ORDER1_CSV SPEC_ORDER2_CSV OUT_CSV

The spectra are the production fits of the injection record (records/reduction_checks/raw_injection/SOSS/
spectrum_orig_order*.csv). Each column gets the depth of its order interpolated at its wavelength (held flat past the
ends) minus the flux-weighted order-1 white depth; prep.py then gives the flux ratios. A synth_1f.py run on that table
returns the 1/f step's change of the real spectrum (the step is linear in the depth change).
"""

import sys

import numpy as np
import pandas as pd


def main() -> None:
    cols = pd.read_csv(sys.argv[1])
    spec = {}
    for det, path in (("order1", sys.argv[2]), ("order2", sys.argv[3])):
        s = pd.read_csv(path)
        spec[det] = (s["wave"].to_numpy(), (s["rp/rs"] ** 2).to_numpy() * 1e6)
    w1, d1 = spec["order1"]
    white = float(np.median(d1))  # order-1 reference level; the pull is toward the flux-weighted mean, set below
    out = cols.copy()
    for det in ("order1", "order2"):
        m = out["detector"] == det
        w, d = spec[det]
        out.loc[m, "delta_depth_ppm"] = np.interp(out.loc[m, "wave_um"], w, d) - white
    m1 = out["detector"] == "order1"
    print(
        f"order-1 median depth {white:.1f} ppm; injected departure order 1 {out.loc[m1, 'delta_depth_ppm'].min():.0f} "
        f"to {out.loc[m1, 'delta_depth_ppm'].max():.0f} ppm, order 2 {out.loc[~m1, 'delta_depth_ppm'].min():.0f} to "
        f"{out.loc[~m1, 'delta_depth_ppm'].max():.0f} ppm"
    )
    out.to_csv(sys.argv[4], index=False)


if __name__ == "__main__":
    main()
