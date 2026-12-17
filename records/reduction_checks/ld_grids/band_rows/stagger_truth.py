"""Known-answer test of three band integrations on a coarse wavelength grid, with a Stagger model as the truth.

usage: stagger_truth.py LABEL LD_DIR MPS_MODEL_FILE BINS_FILE MODE M_H TEFF LOGG ORBIT_JSON DETECTOR PERIOD_D

The Stagger node nearest the star is finely sampled, so ExoTiC-LD's own band integration of it is the truth for
that model. Its intensities are averaged over the wavelength intervals of the MPS-ATLAS rows (MPS_MODEL_FILE,
written by code/reduction_pipeline/prefetch_ld.py; an MPS-ATLAS row is the mean intensity of its interval). The
band coefficients are then computed from the averaged model three ways: "as written" (ExoTiC-LD on the coarse
rows), "resampled" (the rows interpolated linearly in wavelength, NFINE points per interval) and "stepped" (each
row held over its own interval). Each set is turned into a depth error by fitting Rp/R* alone to a noiseless
light curve made with the true coefficients, on the visit's fitted orbit.
"""

import json
import sys

import batman
import numpy as np
from exotic_ld import StellarLimbDarkening
from scipy.optimize import minimize_scalar

NFINE = 40  # points per coarse wavelength interval in the resampled model
AA_PER_UM = 1e4
MU_MIN = 0.1  # Eureka!'s `minmu` in the driver's Stage 4 template
PAD_AA = 1000.0  # coarse rows kept beyond the first and last band, in angstroms
HALF_WINDOW_D = 0.15  # days each side of mid-transit in the light curve
N_POINTS = 2000
SO2_UM = (3.95, 4.15)  # band centres counted as the SO2 feature


def depth_error(orbit: dict, period: float, u_true: np.ndarray, u_test: np.ndarray) -> float:
    """Return fitted minus true depth in ppm when the coefficients are held at `u_test`."""
    t = np.linspace(-HALF_WINDOW_D, HALF_WINDOW_D, N_POINTS)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.0, period, orbit["rp"], orbit["a_rs"], orbit["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u_true)
    truth = batman.TransitModel(p, t).light_curve(p)
    rp = orbit["rp"]

    def chi2(r: float) -> float:
        p.rp, p.u = r, list(u_test)
        return float(np.sum((batman.TransitModel(p, t).light_curve(p) - truth) ** 2))

    fit = minimize_scalar(chi2, bounds=(0.9 * rp, 1.1 * rp), method="bounded", options={"xatol": 1e-9}).x
    return (fit**2 - rp**2) * 1e6


def main() -> None:
    """Print the depth errors of the two integrations against the Stagger truth."""
    label, direc, mps_file, bins, mode = sys.argv[1:6]
    mh, teff, logg = float(sys.argv[6]), int(float(sys.argv[7])), float(sys.argv[8])
    with open(sys.argv[9]) as f:
        orbit = json.load(f)["detectors"][sys.argv[10]]
    period = float(sys.argv[11])
    lo, hi = np.loadtxt(bins, unpack=True)
    ends = np.append(lo[1:], hi[-1])  # Eureka! 1.4: a band runs from a lower edge to the next lower edge
    star = StellarLimbDarkening(mh, teff, logg, "stagger", direc)
    wave, mus, inten = star.stellar_wavelengths, star.mus, star.stellar_intensities
    tw = star._read_sensitivity_data(mode)[0]
    inside = (lo * AA_PER_UM >= tw[0]) & (ends * AA_PER_UM <= tw[-1])
    lo_aa, end_aa = lo[inside] * AA_PER_UM, ends[inside] * AA_PER_UM

    rows = np.genfromtxt(mps_file, skip_header=2, usecols=[0]) * AA_PER_UM
    rows = rows[(rows > lo_aa[0] - PAD_AA) & (rows < end_aa[-1] + PAD_AA)]
    edges = np.concatenate(
        [[1.5 * rows[0] - 0.5 * rows[1]], 0.5 * (rows[:-1] + rows[1:]), [1.5 * rows[-1] - 0.5 * rows[-2]]]
    )
    counts = np.array([np.sum((wave >= a) & (wave < b)) for a, b in zip(edges[:-1], edges[1:], strict=True)])
    if counts.min() == 0:
        raise ValueError(f"{label}: a coarse interval holds no Stagger row, so it has no average")
    coarse = np.array(
        [inten[(wave >= a) & (wave < b)].mean(axis=0) for a, b in zip(edges[:-1], edges[1:], strict=True)]
    )
    fine_wave = np.unique(
        np.concatenate([np.linspace(a, b, NFINE, endpoint=False) for a, b in zip(rows[:-1], rows[1:], strict=True)])
    )
    fine = np.column_stack([np.interp(fine_wave, rows, coarse[:, k]) for k in range(mus.size)])
    # stepped: each coarse row's value held over its own interval (the rows are interval means)
    step_wave = np.unique(
        np.concatenate([np.linspace(a, b, NFINE, endpoint=False) for a, b in zip(edges[:-1], edges[1:], strict=True)])
    )
    stepped = coarse[np.clip(np.searchsorted(edges, step_wave, side="right") - 1, 0, rows.size - 1)]

    def coeffs(wv: np.ndarray, it: np.ndarray) -> np.ndarray:
        sld = StellarLimbDarkening(
            ld_data_path=direc, ld_model="custom", custom_wavelengths=wv, custom_mus=mus, custom_stellar_model=it
        )
        return np.array(
            [sld.compute_quadratic_ld_coeffs([a, b], mode, mu_min=MU_MIN) for a, b in zip(lo_aa, end_aa, strict=True)]
        )

    u_true, u_written, u_resampled = coeffs(wave, inten), coeffs(rows, coarse), coeffs(fine_wave, fine)
    u_stepped = coeffs(step_wave, stepped)
    err_written = np.array([depth_error(orbit, period, a, b) for a, b in zip(u_true, u_written, strict=True)])
    err_resampled = np.array([depth_error(orbit, period, a, b) for a, b in zip(u_true, u_resampled, strict=True)])
    err_stepped = np.array([depth_error(orbit, period, a, b) for a, b in zip(u_true, u_stepped, strict=True)])
    mid = 0.5 * (lo_aa + end_aa) / AA_PER_UM
    so2 = (mid >= SO2_UM[0]) & (mid <= SO2_UM[1])
    n_rows = np.array([np.sum((rows > a) & (rows < b)) for a, b in zip(lo_aa, end_aa, strict=True)])
    print(
        f"{label}: Stagger node nearest Teff {teff} logg {logg} [M/H] {mh}; {lo_aa.size} bands, "
        f"coarse rows per band {n_rows.min()}-{n_rows.max()}, depth {orbit['rp'] ** 2 * 1e6:.0f} ppm"
    )
    for name, err, u in (
        ("as written", err_written, u_written),
        ("resampled", err_resampled, u_resampled),
        ("stepped", err_stepped, u_stepped),
    ):
        i = int(np.argmax(np.abs(err)))
        line = (
            f"  {name:10s} depth error: rms {np.sqrt(np.mean(err**2)):5.2f} ppm, mean {err.mean():+5.2f}, "
            f"largest {err[i]:+6.2f} at {mid[i]:.3f} um ({n_rows[i]} rows); "
            f"max |du1| {np.abs(u - u_true)[:, 0].max():.5f} |du2| {np.abs(u - u_true)[:, 1].max():.5f}"
        )
        if so2.any():
            line += f"; SO2 bins mean {err[so2].mean():+5.2f} largest {np.abs(err[so2]).max():5.2f}"
        print(line)


if __name__ == "__main__":
    main()
