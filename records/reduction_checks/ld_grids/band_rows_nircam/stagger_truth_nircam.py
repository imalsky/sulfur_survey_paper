"""Known-answer test of three band integrations on a coarse wavelength grid, with a Stagger model as the truth.

usage: stagger_truth_nircam.py LABEL LD_DIR MPS_MODEL_FILE BINS_FILE MODE M_H TEFF LOGG ORBIT_JSON DETECTOR PERIOD_D
       OUT_CSV

A copy of records/reduction_checks/ld_grids/band_rows/stagger_truth.py, changed for NIRCam only where marked
"NIRCam copy": the F444 throughput extended as Eureka! 1.4 does it; the rows-per-band counts, the driver's row
distance guard and the bands outside the throughput printed; the two integrations also compared on the host's
own MPS-ATLAS model; one CSV row per band written to OUT_CSV.

The Stagger node nearest the star is finely sampled, so ExoTiC-LD's own band integration of it is the truth for
that model. Its intensities are averaged over the wavelength intervals of the MPS-ATLAS rows (MPS_MODEL_FILE,
written by code/reduction_pipeline/prefetch_ld.py; an MPS-ATLAS row is the mean intensity of its interval). The
band coefficients are then computed from the averaged model three ways: "as written" (ExoTiC-LD on the coarse
rows), "resampled" (the rows interpolated linearly in wavelength, NFINE points per interval) and "stepped" (each
row held over its own interval). Each set is turned into a depth error by fitting Rp/R* alone to a noiseless
light curve made with the true coefficients, on the visit's fitted orbit.
"""

import itertools
import json
import sys
from pathlib import Path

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
# NIRCam copy: Eureka! 1.4 generate_LD.py:111-131 appends a degree-7 fit of the F444 throughput above 4.2 um out to
# 5.045 um and passes it as a custom throughput. Its switch (line 112) compares the band edges, already in angstroms
# (line 78), with the throughput edge in um, so it is on for every F444W visit.
F444_MODE = "JWST_NIRCam_F444"
F444_FIT_FROM_AA, F444_TO_AA, F444_DEG, F444_NPTS = 42000, 50450, 7, 1000
GUARD_UM = 0.025  # code/reduction_pipeline/reduce.py LD_MAX_ROW_DISTANCE_UM
CSV_HEAD = (
    "lo_um,end_um,mid_um,rows_inside,row_distance_um,err_written_ppm,err_resampled_ppm,err_stepped_ppm,"
    "mps_written_minus_resampled_ppm\n"
)


def throughput(tw: np.ndarray, tp: np.ndarray, mode: str) -> tuple[str, np.ndarray | None, np.ndarray | None]:
    """NIRCam copy: return the mode, wavelengths and throughput ExoTiC-LD gets from Eureka! 1.4."""
    if mode != F444_MODE:
        return mode, None, None
    use = tw > F444_FIT_FROM_AA
    wav = np.linspace(tw[-1], F444_TO_AA, F444_NPTS)
    ext = np.polyval(np.polyfit(tw[use], tp[use], deg=F444_DEG), wav)
    ext[ext < 0] = 0
    return "custom", np.append(tw, wav), np.append(tp, ext)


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
    orbit = json.loads(Path(sys.argv[9]).read_text())["detectors"][sys.argv[10]]
    period = float(sys.argv[11])
    lo, hi = np.loadtxt(bins, unpack=True)
    ends = np.append(lo[1:], hi[-1])  # Eureka! 1.4: a band runs from a lower edge to the next lower edge
    star = StellarLimbDarkening(mh, teff, logg, "stagger", direc)
    wave, mus, inten = star.stellar_wavelengths, star.mus, star.stellar_intensities
    # NIRCam copy: the throughput Eureka! passes (extended for F444W)
    tmode, cw, ct = throughput(*star._read_sensitivity_data(mode), mode)
    tw = cw if cw is not None else star._read_sensitivity_data(mode)[0]
    inside = (lo * AA_PER_UM >= tw[0]) & (ends * AA_PER_UM <= tw[-1])
    lo_aa, end_aa = lo[inside] * AA_PER_UM, ends[inside] * AA_PER_UM

    all_rows = np.genfromtxt(mps_file, skip_header=2, usecols=[0]) * AA_PER_UM
    # NIRCam copy: the guard of reduce.py `check_ld_rows`, on every band of the file
    guard = np.abs(all_rows[:, None] / AA_PER_UM - 0.5 * (lo + ends)).min(axis=0)
    rows = all_rows[(all_rows > lo_aa[0] - PAD_AA) & (all_rows < end_aa[-1] + PAD_AA)]
    edges = np.concatenate(
        [[1.5 * rows[0] - 0.5 * rows[1]], 0.5 * (rows[:-1] + rows[1:]), [1.5 * rows[-1] - 0.5 * rows[-2]]]
    )
    counts = np.array([np.sum((wave >= a) & (wave < b)) for a, b in itertools.pairwise(edges)])
    if counts.min() == 0:
        raise ValueError(f"{label}: a coarse interval holds no Stagger row, so it has no average")
    coarse = np.array([inten[(wave >= a) & (wave < b)].mean(axis=0) for a, b in itertools.pairwise(edges)])
    fine_wave = np.unique(
        np.concatenate([np.linspace(a, b, NFINE, endpoint=False) for a, b in itertools.pairwise(rows)])
    )
    fine = np.column_stack([np.interp(fine_wave, rows, coarse[:, k]) for k in range(mus.size)])
    # stepped: each coarse row's value held over its own interval (the rows are interval means)
    step_wave = np.unique(
        np.concatenate([np.linspace(a, b, NFINE, endpoint=False) for a, b in itertools.pairwise(edges)])
    )
    stepped = coarse[np.clip(np.searchsorted(edges, step_wave, side="right") - 1, 0, rows.size - 1)]

    def coeffs(wv: np.ndarray, it: np.ndarray, mu: np.ndarray = mus) -> np.ndarray:
        sld = StellarLimbDarkening(
            ld_data_path=direc, ld_model="custom", custom_wavelengths=wv, custom_mus=mu, custom_stellar_model=it
        )
        return np.array(
            [
                sld.compute_quadratic_ld_coeffs([a, b], tmode, cw, ct, mu_min=MU_MIN)
                for a, b in zip(lo_aa, end_aa, strict=True)
            ]
        )

    u_true, u_written, u_resampled = coeffs(wave, inten), coeffs(rows, coarse), coeffs(fine_wave, fine)
    u_stepped = coeffs(step_wave, stepped)
    err_written = np.array([depth_error(orbit, period, a, b) for a, b in zip(u_true, u_written, strict=True)])
    err_resampled = np.array([depth_error(orbit, period, a, b) for a, b in zip(u_true, u_resampled, strict=True)])
    err_stepped = np.array([depth_error(orbit, period, a, b) for a, b in zip(u_true, u_stepped, strict=True)])
    # NIRCam copy: the two integrations on the host's own MPS-ATLAS model (band_rows.py's comparison), as depth
    mps_mus = np.flip(np.genfromtxt(mps_file, skip_header=1, max_rows=1))
    mps_int = np.flip(np.genfromtxt(mps_file, skip_header=2)[:, 1:], axis=1)
    keep = (all_rows > lo_aa[0] - PAD_AA) & (all_rows < end_aa[-1] + PAD_AA)
    mps_fine = np.column_stack([np.interp(fine_wave, all_rows[keep], mps_int[keep, k]) for k in range(mps_mus.size)])
    u_mps_w, u_mps_r = coeffs(all_rows, mps_int, mps_mus), coeffs(fine_wave, mps_fine, mps_mus)
    mps_diff = np.array([depth_error(orbit, period, a, b) for a, b in zip(u_mps_r, u_mps_w, strict=True)])
    mid = 0.5 * (lo_aa + end_aa) / AA_PER_UM
    so2 = (mid >= SO2_UM[0]) & (mid <= SO2_UM[1])
    n_rows = np.array([np.sum((rows > a) & (rows < b)) for a, b in zip(lo_aa, end_aa, strict=True)])
    g = int(np.argmax(guard))
    sys.stdout.write(
        f"{label}: Stagger node nearest Teff {teff} logg {logg} [M/H] {mh}; {lo_aa.size} bands "
        f"({np.sum(np.logical_not(inside))} outside the throughput {tw[0] / AA_PER_UM:.4f}-{tw[-1] / AA_PER_UM:.4f} "
        f"um, mode {tmode}), coarse rows per band {n_rows.min()}-{n_rows.max()} (0: {np.sum(n_rows == 0)}, "
        f"1: {np.sum(n_rows == 1)}, 2+: {np.sum(n_rows >= 2)}), depth {orbit['rp'] ** 2 * 1e6:.0f} ppm; "
        f"largest row distance {guard[g]:.4f} um at {0.5 * (lo[g] + ends[g]):.4f} um "
        f"(guard {GUARD_UM}: {np.sum(guard > GUARD_UM)} bands over)\n"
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
        sys.stdout.write(line + "\n")
    # NIRCam copy: as written minus resampled, on the Stagger-averaged model and on the host's MPS-ATLAS model
    for name, d in (
        ("written-resampled, Stagger test", err_written - err_resampled),
        ("same, MPS-ATLAS host", mps_diff),
    ):
        i = int(np.argmax(np.abs(d)))
        sys.stdout.write(
            f"  {name}: rms {np.sqrt(np.mean(d**2)):5.2f} ppm, mean {d.mean():+5.2f}, largest {d[i]:+6.2f} at "
            f"{mid[i]:.3f} um ({n_rows[i]} rows)\n"
        )
    table = np.column_stack(
        [
            lo_aa / AA_PER_UM,
            end_aa / AA_PER_UM,
            mid,
            n_rows,
            guard[inside],
            err_written,
            err_resampled,
            err_stepped,
            mps_diff,
        ]
    )
    with Path(sys.argv[12]).open("w") as f:
        f.write(CSV_HEAD)
        np.savetxt(f, table, fmt=["%.6f", "%.6f", "%.6f", "%d", "%.5f", "%.3f", "%.3f", "%.3f", "%.3f"], delimiter=",")


if __name__ == "__main__":
    main()
