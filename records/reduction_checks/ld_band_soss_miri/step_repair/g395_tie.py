"""Tie g395_step.py to the G395 record (stagger_truth.py) on HAT-P-12b NRS1: arm A, one change at a time.

usage: g395_tie.py LD_DIR MODELS_DIR   (Eureka! Python -E -s)

Changes from the record to g395_step.py: bands lo..next lo -> [lo, hi]; truth shipped ExoTiC-LD on full Stagger ->
exact; Stagger averaged over midpoint intervals -> the driver's intervals. Prints A's largest bin and largest SO2 bin.
"""

import json
import sys
from pathlib import Path

import numpy as np
from exotic_ld import StellarLimbDarkening
from exotic_ld.ld_laws import quadratic_ld_law

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[3]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(PAPER / "records" / "reduction_checks" / "ld_grids" / "band_rows"))
import ld_patch  # noqa: E402
from stagger_truth import MU_MIN, SO2_UM, depth_error  # noqa: E402

AA, PAD = 1e4, 1000.0
direc, models = sys.argv[1], sys.argv[2]
t, det, mode, star, per = "HAT-P-12b", "nrs1", "JWST_NIRSpec_G395M", (-0.29, 4650, 4.61), 3.2130598
orbit = json.loads((PAPER / "data" / "inhouse_reductions" / t / "orbit.json").read_text())["detectors"][det]
lo, hi = np.loadtxt(PAPER / "data" / "inhouse_reductions" / t / det / "bins_sci.txt", unpack=True)
st = StellarLimbDarkening(*star, "stagger", direc, verbose=0)
sw, mus, si = st.stellar_wavelengths, st.mus, st.stellar_intensities
tw, tp = st._read_sensitivity_data(mode)
rows_all = np.genfromtxt(Path(models) / f"{t}.txt", skip_header=2, usecols=[0]) * AA


def run(bands, truth, edges_kind):
    """Arm A against one truth, on one set of bands and one kind of interval edges: a summary line."""
    a_, b_ = bands
    inside = (a_ * AA >= tw[0]) & (b_ * AA <= tw[-1])
    la, ha = a_[inside] * AA, b_[inside] * AA
    if edges_kind == "mid":
        r = rows_all[(rows_all > la[0] - PAD) & (rows_all < ha[-1] + PAD)]
        e = np.concatenate([[1.5 * r[0] - 0.5 * r[1]], 0.5 * (r[:-1] + r[1:]), [1.5 * r[-1] - 0.5 * r[-2]]])
    else:
        e_all = ld_patch.interval_edges(rows_all, 9000.0)
        k = np.flatnonzero((rows_all > min(9000.0, la[0]) - PAD) & (rows_all < ha[-1] + PAD))
        r, e = rows_all[k], e_all[np.r_[k, k[-1] + 1]]
    coarse = np.array([si[(sw >= x) & (sw < y)].mean(axis=0) for x, y in zip(e[:-1], e[1:], strict=True)])
    full = StellarLimbDarkening(ld_data_path=direc, ld_model="custom", custom_wavelengths=sw, custom_mus=mus,
                                custom_stellar_model=si, verbose=0)
    crs = StellarLimbDarkening(ld_data_path=direc, ld_model="custom", custom_wavelengths=r, custom_mus=mus,
                               custom_stellar_model=coarse, verbose=0)
    err = []
    for a, b in zip(la, ha, strict=True):
        if truth == "shipped":
            u_t = full.compute_quadratic_ld_coeffs([a, b], mode, mu_min=MU_MIN)
        else:
            i_mu = ld_patch.band_integral(a, b, sw, si, tw, tp)
            full.I_mu = i_mu / i_mu[0]
            u_t = full._fit_ld_law(quadratic_ld_law, MU_MIN, False)
        err.append(depth_error(orbit, per, u_t, crs.compute_quadratic_ld_coeffs([a, b], mode, mu_min=MU_MIN)))
    err = np.array(err)
    mid = 0.5 * (la + ha) / AA
    so2 = (mid >= SO2_UM[0]) & (mid <= SO2_UM[1])
    i = int(np.argmax(np.abs(err)))
    return (f"largest {err[i]:+6.2f} at {mid[i]:.3f} um, SO2 largest {np.abs(err[so2]).max():5.2f}, "
            f"rms {np.sqrt(np.mean(err**2)):.2f}")


record_bands = (lo, np.append(lo[1:], hi[-1]))
own_bands = (lo, hi)
print(f"bins: max |hi - next lo| {np.abs(hi[:-1] - lo[1:]).max():.6f} um")
for label, args in (("record (lo..next lo, shipped truth, midpoint)", (record_bands, "shipped", "mid")),
                    ("+ own bands [lo, hi]", (own_bands, "shipped", "mid")),
                    ("+ exact truth", (own_bands, "exact", "mid")),
                    ("+ driver intervals (= g395_step.py A)", (own_bands, "exact", "drv"))):
    print(f"A, {label:48s}: {run(*args)}")
