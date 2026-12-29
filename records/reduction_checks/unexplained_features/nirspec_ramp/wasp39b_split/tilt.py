"""Does the early-minus-late depth of NIRSpec NRS1 grow with the column flux? k = slope / 0.012 of the depth per 1e5 e-.

k = 1 is the full line of ramp_halves_and_flux.py, k = 0 a change that a free offset takes up. Run from the top of the
repository: tilt.py forecast (WASP-39b's expected error from its production spectra; the other two measured), or
tilt.py measure FOLDER (WASP-39b_nrs1_<all, early, late>_hw4_spec.npz in FOLDER).
"""
import sys
from pathlib import Path

import batman
import h5py
import numpy as np

sys.path.insert(0, "records/reduction_checks/mode_and_detector_agreement")
import w107_light_curves as lc

LAW = 0.012
OLD = Path("/scratch/imalsky/w107_nrs1_charge")
VISITS = {  # folder, period (day), integrations left out, first integration after a tilt event, fit
    "WASP-107b": ("WASP-107b_G395H", 5.7214742, [(0, 1), (803, 840)], None, None),
    "HAT-P-1b": ("HAT-P-1b", 4.46529976, [(0, 1)], None, "hatp1b"),
    "WASP-39b": ("WASP-39b", 4.0552941, [(0, 1), (270, 273)], 270, "wasp39b"),
}
WIDE = np.append(np.arange(2.8, 3.65, 0.1), 3.7)


def load(planet):
    folder, _, clips, _, _ = VISITS[planet]
    visit = lc.load(folder, "nrs1", clips)
    newest = sorted((lc.OURS / folder / "nrs1").glob("Stage3/*/*/S3_*_SpecData.h5"))[-1]
    with h5py.File(newest) as f:
        visit.flux, visit.wave_um = f["optspec"][:].astype(float), f["wave_1d"][:].astype(float)
    return visit


def depths(planet, visit, curves, edges, difference):
    """lc.depths with a flux step at the visit's tilt event: depth and covariance in ppm."""
    _, period, _, first, _ = VISITS[planet]
    p = batman.TransitParams()
    p.t0, p.per, p.ecc, p.w, p.a, p.inc, p.limb_dark = 0.0, period, 0.0, 90.0, visit.orbit["a_rs"], visit.orbit["inc"], "quadratic"
    ratio, t = visit.orbit["rp"], visit.time_day
    depth, error, residuals = [], [], []
    for centre, curve in zip((edges[1:] + edges[:-1]) / 2, curves, strict=True):
        p.u = [float(np.interp(centre, visit.ld_wave_um, visit.ld[:, i])) for i in (0, 1)]
        p.rp = ratio
        m = batman.TransitModel(p, t)
        model = m.light_curve(p)
        p.rp = ratio * lc.DEPTH_STEP
        slope = (m.light_curve(p) - model) / (ratio**2 * (lc.DEPTH_STEP**2 - 1))
        flat = np.ones_like(t) if difference else model
        design = [flat, flat * t, slope] + ([] if first is None else [flat * (np.arange(t.size) >= first)])
        design, use = np.array(design).T, visit.kept.copy()
        for _ in range(3):
            c = np.linalg.lstsq(design[use], curve[use], rcond=None)[0]
            r = curve - design @ c
            sigma = lc.MAD_TO_SIGMA * np.median(abs(r[use]))
            use &= abs(r) < lc.CLIP_SIGMA * sigma
        depth.append(c[2] if difference else ratio**2 + c[2] / c[0])
        error.append(sigma * np.sqrt(np.linalg.inv(design[use].T @ design[use])[2, 2]))
        residuals.append(r)
    corr = np.corrcoef(np.array(residuals)[:, visit.kept])
    return 1e6 * np.array(depth), 1e12 * corr * np.outer(error, error)


def edges_of(planet):
    """Bin edges: those of the survey fit (R = 100), or 0.1 um steps."""
    case = VISITS[planet][4]
    out = {"0.1 um": WIDE}
    if case:
        o = np.load(f"/home/imalsky/VULCAN_Project/vulcan-retrieval/output/survey/{case}_all_nautilus/observations.npz")
        q = o["group"].astype(str) == "NRS1"
        if np.abs(o["wl_lo"][q][1:] - o["wl_hi"][q][:-1]).max() > 1e-4:
            raise ValueError("the fit's bins leave gaps")
        out["fit bins"] = np.append(o["wl_lo"][q], o["wl_hi"][q][-1])
    return out


def level(visit, flux, edges):
    out = np.nanmedian(flux[abs(visit.time_day) > 0.0625], axis=0)
    return np.array([np.nanmedian(out[(visit.wave_um >= a) & (visit.wave_um < b)]) for a, b in zip(edges[:-1], edges[1:])]) / 1e5


def test(planet, spectra):
    visit = load(planet)
    for name, edges in edges_of(planet).items():
        depth, cov = depths(planet, visit, lc.binned(visit, visit.flux, edges), edges, False)
        x = level(visit, visit.flux, edges)
        design = np.c_[np.ones_like(x), LAW * (x - x.mean()) * depth]
        if spectra is None:
            _, _, e = lc.fit_terms(np.zeros_like(x), 4 * cov, design)
            print(f"{planet} {name}: {len(x)} bins, flux {x.min():.2f}-{x.max():.2f}, forecast error of k {e[1]:.2f}, of the mean {e[0]:.0f} ppm")
            continue
        same = np.nanmax(abs(spectra["all"] / visit.flux - 1))
        d = lc.binned(visit, spectra["early"], edges) - lc.binned(visit, spectra["late"], edges)
        y, c = depths(planet, visit, d, edges, True)
        chi2, v, e = lc.fit_terms(y, c, design)
        flat = lc.fit_terms(y, c, design[:, :1])
        at = [lc.fit_terms(y - k * design[:, 1], c, design[:, :1])[0] for k in (0, 0.5, 1)]
        print(f"{planet} {name}: early minus late {flat[1][0]:+.0f} +- {flat[2][0]:.0f} ppm; k {v[1]:+.2f} +- {e[1]:.2f}, chi2 {chi2:.1f} for {len(x) - 2}; "
              f"chi2 at k = 0, 0.5, 1: {at[0]:.1f}, {at[1]:.1f}, {at[2]:.1f}; full ramp against production {same:.1e}")
        print("   steps", " ".join(f"{a:.0f}" for a in y), "+-", " ".join(f"{a:.0f}" for a in np.sqrt(np.diag(c))))
        print("   flux ", " ".join(f"{a:.2f}" for a in x))


def read(folder, tag):
    return {a: np.load(folder / f"{tag}{a}_hw4_spec.npz")["optspec"].astype(float) for a in ("all", "early", "late")}


if __name__ == "__main__":
    if sys.argv[1] == "forecast":
        test("WASP-39b", None)
        test("HAT-P-1b", None)
        test("WASP-107b", read(OLD / "out", ""))
        test("HAT-P-1b", read(OLD / "out2", "HAT-P-1b_nrs1_"))
    else:
        test("WASP-39b", read(Path(sys.argv[2]), "WASP-39b_nrs1_"))
