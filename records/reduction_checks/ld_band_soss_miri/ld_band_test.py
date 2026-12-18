"""Known-answer test of the limb-darkening band integration on the SOSS and MIRI LRS bins, with Stagger as the truth.

usage: ld_band_test.py MODEL_DIR OUT_CSV NPROC > ld_band_test.log (Eureka! Python -E -s, OMP_NUM_THREADS=1, and a dead
https_proxy, so a Stagger or MPS-ATLAS file missing from the data folder fails instead of downloading)

The G395 and NIRCam test (records/reduction_checks/ld_grids/band_rows*/) on the science and published grids of every
SOSS and MIRI LRS visit of targets.toml, cut to the mode's fit band. Truth: the nearest Stagger node integrated at full
resolution over the exact bin (trapezoid, times the throughput). A, the driver: the node averaged over the host's
MPS-ATLAS row intervals, run through Eureka! 1.4 generate_LD with reduce.py repair_ld_bands. ExoTiC-LD 3.2.1 drops a
band outside its first and last throughput sample, so "tp" (ExoTiC-LD on the full node) isolates that term; C holds
each row over its interval; A_tp and C_tp use the throughput resampled to TP_STEP_AA. Each set gives a depth bias:
Rp/R* alone fitted to a noise-free batman curve made with the true coefficients, on the targets.toml orbit. Bin error:
published on the published grid; on the science grid the published noise scaled by sqrt(published / science width).
"""

import functools
import importlib.util
import itertools
import multiprocessing
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import batman
import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening
from exotic_ld.ld_grids import StellarGrids
from exotic_ld.ld_laws import quadratic_ld_law
from scipy.integrate import trapezoid
from scipy.optimize import minimize_scalar

PAPER = Path(__file__).resolve().parents[3]


def _driver_module(name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, PAPER / "code" / "reduction_pipeline" / f"{name}.py")
    if spec is None or spec.loader is None:
        raise ImportError(f"no driver module {name}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module  # reduce.py imports ld_repairs by name
    spec.loader.exec_module(module)
    return module


_driver_module("ld_repairs")
reduce = _driver_module("reduce")
prefetch_ld = _driver_module("prefetch_ld")

MODES = ("SOSS", "MIRI_LRS")
MU_MIN = 0.1  # `minmu` of templates/SOSS/S4.ecf and templates/miri/S4.ecf
NFINE = 40  # points per coarse interval in C
TP_STEP_AA = 1.0  # resampled throughput step, below the Stagger row spacing of 0.3-5 A
AA_PER_UM = 1e4
PAD_AA = 1000.0  # coarse rows kept beyond the first and last band
HALF_WINDOW_D = 0.15  # days each side of mid-transit in the light curve
N_POINTS = 2000
PPM = 1e6
# The driver's model file rounds a wavelength by 1e-12 A on reading, which moves ExoTiC-LD's curve_fit by up to 1e-8
SAME_PATH_ATOL = 1e-6
SIGMA_LIMIT = 0.1  # the decision rule: every bin's bias below this fraction of its error
STAGGER_SCALE = np.array([1.00, 607.0, 1.54])  # ExoTiC-LD 3.2.1 ld_grids.py `_r_M_H`, `_r_Teff`, `_r_logg`
# HD 209458b MIRI 2667/51 holds the ingress only: exposure BJD 2460140.15757-.45492, mid-transit .48253 (notes.md
# "The visits of the other modes are all public"). Its light curve spans the exposure, in days from mid-transit.
WINDOWS_D = {"HD209458b_MIRI_LRS": (2460140.15757 - 2460140.48253, 2460140.45492 - 2460140.48253)}
FIELDS = (
    "mode,target,detector,grid,lo_um,hi_um,rows_inside,row_distance_um,sigma_ppm,err_a_ppm,err_tp_ppm,"
    "err_a_vs_tp_ppm,err_c_ppm,err_a_tp_ppm,err_c_tp_ppm,host_tp_shift_ppm,du1_a,du2_a,ratio_a,ratio_a_tp,ratio_c_tp"
)


def stagger_node(direc: str, star: tuple[float, int, float]) -> str:
    """Describe the Stagger node ExoTiC-LD takes for a star (nearest in scaled [M/H], Teff, log g)."""
    sg = StellarGrids(*star, "stagger", direc, "", "", "nearest", 0)
    dist, idx = sg._stellar_kd_tree.query(sg.x, k=1)
    node = sg._stellar_kd_tree.data[idx] * STAGGER_SCALE
    return f"[M/H] {node[0]:+.1f} Teff {node[1]:.0f} logg {node[2]:.1f} (dTeff {node[1] - star[1]:+.0f} K)"


@functools.cache
def stagger(direc: str, star: tuple[float, int, float]) -> StellarLimbDarkening:
    """The Stagger node nearest the star, loaded once per process."""
    return StellarLimbDarkening(*star, "stagger", direc)


def fine_coeffs(st: StellarLimbDarkening, tw: np.ndarray, tp: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """Quadratic coefficients of each band [lo, hi] (A), integrating the model at every one of its rows."""
    w, it = st.stellar_wavelengths, st.stellar_intensities
    out = []
    for a, b in zip(lo, hi, strict=True):
        inside = (w > a) & (w < b)
        x = np.concatenate([[a], w[inside], [b]])
        edge = np.array([[np.interp(e, w, it[:, k]) for k in range(st.mus.size)] for e in (a, b)])
        i_x = np.concatenate([edge[:1], it[inside], edge[1:]])
        i_mu = trapezoid(np.interp(x, tw, tp)[:, None] * i_x, x, axis=0)
        st.I_mu = i_mu / i_mu[0]
        out.append(st._fit_ld_law(quadratic_ld_law, MU_MIN, False))
    return np.array(out)


def coeffs(direc: str, model: tuple, lo: np.ndarray, hi: np.ndarray, mode: str, tput: tuple = (None, None)):
    """ExoTiC-LD's quadratic coefficients of a custom model (wavelengths, mus, intensities) on each band [lo, hi] (A).

    `tput` (wavelengths in A, throughput) replaces the mode's file when given.
    """
    wv, mus, it = model
    sld = StellarLimbDarkening(
        ld_data_path=direc, ld_model="custom", custom_wavelengths=wv, custom_mus=mus, custom_stellar_model=it
    )
    m = mode if tput[0] is None else "custom"
    return np.array([sld.compute_quadratic_ld_coeffs([a, b], m, *tput, mu_min=MU_MIN) for a, b in zip(lo, hi)])


def driver_coeffs(model: Path, lo_um: np.ndarray, hi_um: np.ndarray, s: dict) -> np.ndarray:
    """Quadratic coefficients as Stage 4 computes them: Eureka! 1.4 generate_LD with reduce.py repair_ld_bands."""
    from eureka.S4_generate_lightcurves import generate_LD  # noqa: PLC0415

    reduce.repair_ld_bands()
    if s["mode"] == "MIRI_LRS":  # Eureka! 1.4 S3 miri.py sets filter 'LRS'; generate_LD.py builds the mode name
        inst, mode, extra = "miri", "JWST_MIRI_LRS", {"filter": "LRS"}
    else:
        inst, mode, extra = "niriss", f"JWST_NIRISS_SOSSo{s['s4_order']}", {"s4_order": s["s4_order"]}
    if mode != s["ld_mode"]:
        raise ValueError(f"Eureka! would use {mode}, targets.toml says {s['ld_mode']}")
    meta = SimpleNamespace(
        exotic_ld_file=None,
        inst=inst,
        wave_low=list(lo_um),
        wave_hi=list(hi_um),
        nspecchan=lo_um.size,
        exotic_ld_grid="custom",
        custom_si_grid=str(model),
        exotic_ld_direc=s["exotic_ld_direc"],
        minmu=MU_MIN,
        isplots_S4=0,
        verbose=False,
        **extra,
    )
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    log = SimpleNamespace(writelog=lambda *_a, **_k: None)
    return generate_LD.exotic_ld(meta, spec, log)[1]


def depth_bias(orb: dict, u_true: np.ndarray, u_test: np.ndarray) -> float:
    """Fitted minus true depth in ppm when the coefficients are held at `u_test`."""
    t = np.linspace(*orb["window"], N_POINTS)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.0, orb["period"], orb["rp"], orb["a"], orb["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u_true)
    model = batman.TransitModel(p, t)
    truth = model.light_curve(p)
    p.u = list(u_test)

    def chi2(r: float) -> float:
        p.rp = r
        return float(np.sum((model.light_curve(p) - truth) ** 2))

    fit = minimize_scalar(chi2, bounds=(0.9 * orb["rp"], 1.1 * orb["rp"]), method="bounded", options={"xatol": 1e-9})
    return (fit.x**2 - orb["rp"] ** 2) * PPM


def sigmas(s: dict, lo: np.ndarray, hi: np.ndarray, grid: str) -> np.ndarray:
    """Depth error of each bin, ppm: published on the published grid, scaled from it on the science grid."""
    t = pd.read_csv(s["pub_file"])
    plo, phi = t["wave_low"].to_numpy(), t["wave_hig"].to_numpy()
    err = 2 * t["rp/rs"].to_numpy() * 0.5 * (t["rp/rs_err_low"].to_numpy() + t["rp/rs_err_hih"].to_numpy()) * PPM
    if grid == "pub":
        return err[reduce.in_fit_band(s["fit_band_um"], plo, phi)]
    noise = err * np.sqrt(phi - plo)  # ppm per sqrt(um)
    return np.interp(0.5 * (lo + hi), 0.5 * (plo + phi), noise) / np.sqrt(hi - lo)


def run_case(case: tuple[str, str, str, str]) -> tuple[str, list[str]]:  # size-limit-ok: one ordered test
    """Run one grid of one detector; return its log lines and CSV rows."""
    target, det, grid, model_dir = case
    s = reduce.load_settings(target, det)
    direc, mode = s["exotic_ld_direc"], s["ld_mode"]
    star = (float(s["feh"]), int(float(s["teff"])), float(s["logg"]))
    lo, hi = reduce.bin_edges(s["sci_bins"] if grid == "sci" else s["pub_file"])
    keep = reduce.in_fit_band(s["fit_band_um"], lo, hi)
    lo, hi = lo[keep], hi[keep]
    sig = sigmas(s, lo, hi, grid)
    st = stagger(direc, star)
    tw, tp = st._read_sensitivity_data(mode)
    lo_aa, hi_aa = lo * AA_PER_UM, hi * AA_PER_UM
    if lo_aa.min() < tw[0] or hi_aa.max() > tw[-1]:
        raise ValueError(f"{target} {det} {grid}: bins {lo.min()}-{hi.max()} um leave the {mode} throughput")

    # the host's MPS-ATLAS model as the driver writes it, and the Stagger node averaged over its row intervals
    wave, mus, inten = prefetch_ld.interpolated_model(direc, reduce.LD_GRID, *star)
    host = Path(model_dir) / f"{target}_{det}_{grid}_host.txt"
    prefetch_ld.write_intensity_file(host, wave, mus, inten, "host")
    guard = np.abs(wave[:, None] / AA_PER_UM - 0.5 * (lo + hi)).min(axis=0)
    n_rows = np.array([np.sum((wave > a) & (wave < b)) for a, b in zip(lo_aa, hi_aa, strict=True)])
    rows = wave[(wave > lo_aa[0] - PAD_AA) & (wave < hi_aa[-1] + PAD_AA)]
    edges = np.concatenate(
        [[1.5 * rows[0] - 0.5 * rows[1]], 0.5 * (rows[:-1] + rows[1:]), [1.5 * rows[-1] - 0.5 * rows[-2]]]
    )
    w = st.stellar_wavelengths
    parts = [(w >= a) & (w < b) for a, b in itertools.pairwise(edges)]
    if min(p.sum() for p in parts) < 2:
        raise ValueError(f"{target} {det} {grid}: a coarse interval holds fewer than two Stagger rows")
    # float64, as the driver's model file is read back: ExoTiC-LD keeps Stagger's float32
    smu = st.mus.astype(np.float64)
    coarse = np.array([st.stellar_intensities[p].mean(axis=0, dtype=np.float64) for p in parts])
    avg = Path(model_dir) / f"{target}_{det}_{grid}_stagger_avg.txt"
    prefetch_ld.write_intensity_file(avg, rows, smu, coarse, "Stagger averaged over MPS-ATLAS intervals")
    step_w = np.unique(np.concatenate([np.linspace(a, b, NFINE, endpoint=False) for a, b in itertools.pairwise(edges)]))
    stepped = coarse[np.clip(np.searchsorted(edges, step_w, side="right") - 1, 0, rows.size - 1)]

    tp_w = np.append(np.arange(tw[0], tw[-1], TP_STEP_AA), tw[-1])
    fine_tp = (tp_w, np.interp(tp_w, tw, tp))

    u_true = fine_coeffs(st, tw, tp, lo_aa, hi_aa)
    u_tp = np.array([st.compute_quadratic_ld_coeffs([a, b], mode, mu_min=MU_MIN) for a, b in zip(lo_aa, hi_aa)])
    u_a = driver_coeffs(avg, lo, hi, s)
    if not np.allclose(u_a, coeffs(direc, (rows, smu, coarse), lo_aa, hi_aa, mode), rtol=0, atol=SAME_PATH_ATOL):
        raise RuntimeError(f"{target} {det} {grid}: the driver path differs from ExoTiC-LD on [lo, hi]")
    u_c = coeffs(direc, (step_w, smu, stepped), lo_aa, hi_aa, mode)
    u_a_tp = coeffs(direc, (rows, smu, coarse), lo_aa, hi_aa, mode, fine_tp)
    u_c_tp = coeffs(direc, (step_w, smu, stepped), lo_aa, hi_aa, mode, fine_tp)
    u_host_a = driver_coeffs(host, lo, hi, s)
    u_host_tp = coeffs(direc, (wave, mus, inten), lo_aa, hi_aa, mode, fine_tp)

    orb = {"period": s["period"], "rp": s["rp_rs"], "a": s["a_rs"], "inc": s["inc"]}
    orb["window"] = WINDOWS_D.get(target, (-HALF_WINDOW_D, HALF_WINDOW_D))

    def bias(u_ref: np.ndarray, u_test: np.ndarray) -> np.ndarray:
        return np.array([depth_bias(orb, a, b) for a, b in zip(u_ref, u_test, strict=True)])

    err_a, err_tp, err_a_vs_tp = bias(u_true, u_a), bias(u_true, u_tp), bias(u_tp, u_a)
    err_c, err_a_tp, err_c_tp = bias(u_true, u_c), bias(u_true, u_a_tp), bias(u_true, u_c_tp)
    host_d = bias(u_host_a, u_host_tp)
    ratio = err_a / sig
    i = int(np.argmax(np.abs(ratio)))
    j = int(np.argmax(np.abs(err_a)))

    def worst(e: np.ndarray) -> str:
        k = int(np.argmax(np.abs(e)))
        return f"rms {np.sqrt(np.mean(e**2)):.2f} largest {e[k]:+.2f} ppm ({e[k] / sig[k]:+.3f} of its error)"

    log = (
        f"{s['mode']} {target} {det} {grid}: {lo.size} bins {lo[0]:.4f}-{hi[-1]:.4f} um; Stagger node "
        f"{stagger_node(direc, star)}; rows inside 0: {np.sum(n_rows == 0)}, 1: {np.sum(n_rows == 1)}, "
        f"2+: {np.sum(n_rows >= 2)}; largest row distance {guard.max():.4f} um (over the guard: "
        f"{np.sum(guard > reduce.LD_MAX_ROW_DISTANCE_UM)}); depth {s['rp_rs'] ** 2 * PPM:.0f} ppm\n"
        f"  A (driver): rms {np.sqrt(np.mean(err_a**2)):.2f} ppm, largest {err_a[j]:+.2f} ppm at "
        f"{0.5 * (lo[j] + hi[j]):.4f} um ({n_rows[j]} rows); largest/error {ratio[i]:+.3f} at "
        f"{0.5 * (lo[i] + hi[i]):.4f} um ({err_a[i]:+.2f} of {sig[i]:.0f} ppm, {n_rows[i]} rows); bins over "
        f"{SIGMA_LIMIT}: {np.sum(np.abs(ratio) >= SIGMA_LIMIT)}\n"
        f"  throughput term (tp): {worst(err_tp)}; A against tp (the rows' term, as the G395 and NIRCam tests): "
        f"{worst(err_a_vs_tp)}\n"
        f"  C: {worst(err_c)}; A_tp: {worst(err_a_tp)}; C_tp: {worst(err_c_tp)}; on the host's MPS-ATLAS model the "
        f"resampled throughput moves the depth by {worst(host_d)}\n"
    )
    table = []
    for k in range(lo.size):
        du = u_a[k] - u_true[k]
        table.append(
            f"{s['mode']},{target},{det},{grid},{lo[k]:.6f},{hi[k]:.6f},{n_rows[k]},{guard[k]:.5f},{sig[k]:.2f},"
            f"{err_a[k]:.3f},{err_tp[k]:.3f},{err_a_vs_tp[k]:.3f},{err_c[k]:.3f},{err_a_tp[k]:.3f},{err_c_tp[k]:.3f},"
            f"{host_d[k]:.3f},{du[0]:.6f},{du[1]:.6f},{ratio[k]:.4f},{err_a_tp[k] / sig[k]:.4f},"
            f"{err_c_tp[k] / sig[k]:.4f}"
        )
    return log, table


def main() -> None:
    """Run every case in parallel, then print the worst bias per mode, host and grid."""
    model_dir, out_csv, nproc = sys.argv[1], sys.argv[2], int(sys.argv[3])
    targets = reduce.load_targets()
    cases = []
    for t, v in targets.items():
        if not isinstance(v, dict) or v.get("mode") not in MODES:
            continue
        for det in (k for k, d in v.items() if isinstance(d, dict)):
            s = reduce.load_settings(t, det)
            grids = ("sci", "pub") if s["pub_file"] and not s["not_compared"] else ("sci",)
            cases += [(t, det, g, model_dir) for g in grids]
    with multiprocessing.Pool(nproc) as pool:
        results = pool.map(run_case, cases, chunksize=1)
    for log, _ in results:
        sys.stdout.write(log)
    Path(out_csv).write_text(FIELDS + "\n" + "\n".join(r for _, rows in results for r in rows) + "\n")
    df = pd.read_csv(out_csv)
    sys.stdout.write("\nWorst bin per mode, host and grid (A, the driver; ratio = bias / bin error):\n")
    for (mode, target, grid), g in df.groupby(["mode", "target", "grid"], sort=False):
        j, i = g["err_a_ppm"].abs().idxmax(), g["ratio_a"].abs().idxmax()
        sys.stdout.write(
            f"  {mode} {target} {grid}: {len(g)} bins; largest {g.err_a_ppm[j]:+.2f} ppm ({g.detector[j]}, "
            f"{0.5 * (g.lo_um[j] + g.hi_um[j]):.4f} um); largest ratio {g.ratio_a[i]:+.3f} ({g.detector[i]}, "
            f"{0.5 * (g.lo_um[i] + g.hi_um[i]):.4f} um, {g.rows_inside[i]} rows); over {SIGMA_LIMIT}: "
            f"{int((g.ratio_a.abs() >= SIGMA_LIMIT).sum())}\n"
        )
    for (mode, grid), g in df.groupby(["mode", "grid"], sort=False):
        for name, col, err in (
            ("A", "ratio_a", "err_a_ppm"),
            ("A_tp", "ratio_a_tp", "err_a_tp_ppm"),
            ("C_tp", "ratio_c_tp", "err_c_tp_ppm"),
        ):
            i = g[col].abs().idxmax()
            mid = 0.5 * (g.lo_um[i] + g.hi_um[i])
            verdict = "PASS" if g[col].abs().max() < SIGMA_LIMIT else "FAIL"
            sys.stdout.write(
                f"{mode} {grid} {name}: {verdict} at {SIGMA_LIMIT} of a bin error; worst {g[err].abs().max():.2f} ppm, "
                f"worst ratio {g[col][i]:+.3f} ({g.target[i]} {g.detector[i]} {mid:.4f} um); "
                f"bins over: {int((g[col].abs() >= SIGMA_LIMIT).sum())} of {len(g)}\n"
            )


if __name__ == "__main__":
    main()
