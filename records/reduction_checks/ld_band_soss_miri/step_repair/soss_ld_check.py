"""Same-model check of the limb-darkening band integration on the SOSS and MIRI LRS bins.

usage: soss_ld_check.py OUT_CSV NPROC [TARGET_FILTER [MODES]]   (Eureka! Python -E -s -I, OMP_NUM_THREADS=1)

Per bin, quadratic coefficients (mu_min 0.1, ExoTiC-LD's own least-squares fit) from:
  N        ExoTiC-LD 3.2.1 as shipped on the host's interpolated MPS-ATLAS model (the driver's path)
  N_tp     the same with the throughput resampled to 1 A (the record's "A_tp" on the host model)
  FIX      ld_patch: both interpolants on their full arrays, exact rule over the band (points between row centres)
  FIX_tp   FIX with the 1 A throughput
  T_step   truth 1: each MPS-ATLAS row held over its Kurucz interval (the model's meaning: ODF interval means),
           exact over the bin, throughput linear on its full file
  T_lin    truth 2: rows as points, linear between centres, extended to the bin edges (= FIX up to the rule)
  STG      the nearest Stagger node at full resolution, exact over the bin (the record's truth)
  STGAVG_* the same node averaged over the MPS-ATLAS intervals: N (ExoTiC-LD), FIX (points), STEP (held)
  MNODE    MPS-ATLAS at the Stagger node's parameters (T_step reading): grid difference against STG
Depth bias: noise-free batman, Rp with c0 and c1 (linear baseline) free and the orbit fixed, as templates/SOSS/S5.epf,
over the visit's exposure window; "rp-only +-0.15 d" is the record's method.
"""

import importlib.util
import re
import sys
from multiprocessing import Pool
from pathlib import Path

import batman
import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening
from exotic_ld.ld_grids import StellarGrids
from exotic_ld.ld_laws import quadratic_ld_law
from scipy.optimize import least_squares, minimize_scalar

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ld_patch  # noqa: E402

PAPER = Path(__file__).resolve().parents[4]


def _driver_module(name):
    spec = importlib.util.spec_from_file_location(name, PAPER / "code" / "reduction_pipeline" / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


ld_repairs = _driver_module("ld_repairs")
reduce = _driver_module("reduce")
prefetch_ld = _driver_module("prefetch_ld")
MU_MIN = 0.1
AA = 1e4
PPM = 1e6
ANCHOR = 9000.001  # Kurucz interval edge between the 8990 and 9010 A rows
STAGGER_SCALE = np.array([1.00, 607.0, 1.54])
N_POINTS = 2000
WINDOWS_D = {"HD209458b_MIRI_LRS": (2460140.15757 - 2460140.48253, 2460140.45492 - 2460140.48253)}


def fit(sld, i_mu):
    """Quadratic coefficients fitted to I(mu) by ExoTiC-LD's own least squares."""
    sld.I_mu = np.asarray(i_mu, float) / i_mu[0]
    return np.asarray(sld._fit_ld_law(quadratic_ld_law, MU_MIN, False), float)


def custom(w, mus, it, direc):
    """An ExoTiC-LD model from given wavelengths (A), angles and intensities."""
    return StellarLimbDarkening(
        ld_data_path=direc, ld_model="custom", custom_wavelengths=w, custom_mus=mus, custom_stellar_model=it
    )


def window(s, target):
    """The visit's exposure window in days from mid-transit, after the start trim."""
    if target in WINDOWS_D:
        return WINDOWS_D[target]
    ev = s.get("transit_evidence", "")
    m = re.search(r"predicted mid-transit ([\d.]+) BJD_TDB.*?\(([\d.]+)-([\d.]+)\)", ev)
    if not m:
        return (-0.15, 0.15)
    mid, t0, t1 = map(float, m.groups())
    return (t0 - mid + float(s.get("start_trim_s", 0)) / 86400.0, t1 - mid)


def make_bias(s, target):
    """Depth-error functions (ppm) on the visit's window and on +-0.15 d, and the window."""
    win = window(s, target)
    t = np.linspace(*win, N_POINTS)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.0, s["period"], s["rp_rs"], s["a_rs"], s["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", [0.3, 0.2]
    model = batman.TransitModel(p, t)
    rp0 = s["rp_rs"]
    tt = np.linspace(-0.15, 0.15, N_POINTS)
    model2 = batman.TransitModel(p, tt)

    def bias(u_true, u_test):
        p.rp, p.u = rp0, list(u_true)
        truth = model.light_curve(p)

        def res(x):
            p.rp, p.u = x[0], list(u_test)
            return model.light_curve(p) * (x[1] + x[2] * t) - truth

        r = least_squares(res, [rp0, 1.0, 0.0], xtol=1e-14, ftol=1e-14, gtol=1e-14, x_scale=[0.01, 1e-4, 1e-4])
        return (r.x[0] ** 2 - rp0**2) * PPM

    def bias_rp_only(u_true, u_test):
        p.rp, p.u = rp0, list(u_true)
        truth = model2.light_curve(p)

        def chi2(r):
            p.rp, p.u = r, list(u_test)
            return float(np.sum((model2.light_curve(p) - truth) ** 2))

        f = minimize_scalar(chi2, bounds=(0.9 * rp0, 1.1 * rp0), method="bounded", options={"xatol": 1e-10})
        return (f.x**2 - rp0**2) * PPM

    return bias, bias_rp_only, win


def sigmas(s, lo, hi, grid, det):
    """Published (pub grid) or published scaled by sqrt(width) (sci grid); in-house where a spectrum exists."""
    t = pd.read_csv(s["pub_file"])
    plo, phi = t["wave_low"].to_numpy(), t["wave_hig"].to_numpy()
    err = 2 * t["rp/rs"].to_numpy() * 0.5 * (t["rp/rs_err_low"].to_numpy() + t["rp/rs_err_hih"].to_numpy()) * PPM
    clamp = np.zeros(lo.size, bool)
    if grid == "pub":
        sig = err[reduce.in_fit_band(s["fit_band_um"], plo, phi)]
    else:
        noise = err * np.sqrt(phi - plo)
        mid = 0.5 * (lo + hi)
        pmid = 0.5 * (plo + phi)
        sig = np.interp(mid, pmid, noise) / np.sqrt(hi - lo)
        clamp = (mid < pmid.min()) | (mid > pmid.max())
    return sig, clamp


def inhouse_sigma(target, det, lo, hi):
    """Depth errors (ppm) of our SOSS spectrum on the same bins, NaN where it has none."""
    f = PAPER / "data" / "inhouse_reductions" / target / "spectrum" / f"SOSS_{det.upper()}_R100.csv"
    out = np.full(lo.size, np.nan)
    if not f.exists():
        return out
    t = pd.read_csv(f)
    for k, (a, b) in enumerate(zip(lo, hi)):
        j = np.where((np.abs(t["wave_low"] - a) < 1e-5) & (np.abs(t["wave_hig"] - b) < 1e-5))[0]
        if j.size:
            r = t.iloc[j[0]]
            out[k] = 2 * r["rp/rs"] * 0.5 * (r["rp/rs_err_low"] + r["rp/rs_err_hih"]) * PPM
    return out


def run_case(case):
    """Every integration and its depth error for one target, detector and grid."""
    target, det, grid = case
    s = reduce.load_settings(target, det)
    direc, mode = s["exotic_ld_direc"], s["ld_mode"]
    star = (float(s["feh"]), int(float(s["teff"])), float(s["logg"]))
    lo, hi = reduce.bin_edges(s["sci_bins"] if grid == "sci" else s["pub_file"])
    keep = reduce.in_fit_band(s["fit_band_um"], lo, hi)
    lo, hi = lo[keep], hi[keep]
    la, ha = lo * AA, hi * AA

    # models
    w, mus, it = prefetch_ld.interpolated_model(direc, reduce.LD_GRID, *star)
    edges = ld_patch.interval_edges(w, ANCHOR)
    lo_k, hi_k = la.min() - 2000, ha.max() + 2000
    sel = (edges[:-1] > lo_k) & (edges[1:] < hi_k)
    if not np.all((edges[:-1][sel] < w[sel]) & (w[sel] < edges[1:][sel])):
        raise RuntimeError(f"{target}: interval edges inconsistent")
    xs_step, ys_step = ld_patch.step_sampled(w, it, edges, lo_k, hi_k)

    sg = StellarGrids(*star, "stagger", direc, "", "", "nearest", 0)
    _, idx = sg._stellar_kd_tree.query(sg.x, k=1)
    node = sg._stellar_kd_tree.data[idx] * STAGGER_SCALE
    node_star = (float(round(node[0], 2)), int(round(node[1])), float(round(node[2], 2)))
    st = StellarLimbDarkening(*star, "stagger", direc)
    sw = st.stellar_wavelengths.astype(float)
    si = st.stellar_intensities.astype(float)
    smu = st.mus.astype(float)
    # Stagger averaged over MPS-ATLAS intervals (each interval's mean of the rows inside it)
    jj = np.where(sel)[0]
    s_avg = np.array([si[(sw >= edges[j]) & (sw < edges[j + 1])].mean(axis=0) for j in jj])
    s_avg_rows = w[jj]
    xs_savg, ys_savg = ld_patch.step_sampled(w[jj], s_avg, edges[np.r_[jj, jj[-1] + 1]], lo_k, hi_k)
    wn, musn, itn = prefetch_ld.interpolated_model(direc, reduce.LD_GRID, *node_star)
    xs_nstep, ys_nstep = ld_patch.step_sampled(wn, itn, ld_patch.interval_edges(wn, ANCHOR), lo_k, hi_k)

    tw, tp = st._read_sensitivity_data(mode)
    fw = np.append(np.arange(tw[0], tw[-1], 1.0), tw[-1])
    ftp = np.interp(fw, tw, tp)

    host = custom(w, mus, it, direc)
    s_full = custom(sw, smu, si, direc)
    s_avgm = custom(s_avg_rows, smu, s_avg, direc)
    co = {
        k: []
        for k in (
            "N",
            "N_tp",
            "FIX",
            "FIX_tp",
            "T_step",
            "T_lin",
            "STG",
            "STGAVG_N",
            "STGAVG_FIX",
            "STGAVG_STEP",
            "MNODE",
            "MNODE_STGmu",
        )
    }
    mps_mu_subset = np.array([np.argmin(np.abs(mus - m)) for m in smu])
    for a, b in zip(la, ha):
        ld_patch.revert()
        co["N"].append(host.compute_quadratic_ld_coeffs([a, b], mode, mu_min=MU_MIN))
        co["N_tp"].append(host.compute_quadratic_ld_coeffs([a, b], "custom", fw, ftp, mu_min=MU_MIN))
        co["STGAVG_N"].append(s_avgm.compute_quadratic_ld_coeffs([a, b], mode, mu_min=MU_MIN))
        ld_patch.apply()
        co["FIX"].append(host.compute_quadratic_ld_coeffs([a, b], mode, mu_min=MU_MIN))
        co["FIX_tp"].append(host.compute_quadratic_ld_coeffs([a, b], "custom", fw, ftp, mu_min=MU_MIN))
        co["STGAVG_FIX"].append(s_avgm.compute_quadratic_ld_coeffs([a, b], mode, mu_min=MU_MIN))
        ld_patch.revert()
        co["T_step"].append(fit(host, ld_patch.band_integral(a, b, xs_step, ys_step, tw, tp)))
        co["T_lin"].append(fit(host, ld_patch.band_integral(a, b, w, it, tw, tp)))
        i_stg = ld_patch.band_integral(a, b, sw, si, tw, tp)
        co["STG"].append(fit(s_full, i_stg))
        co["STGAVG_STEP"].append(fit(s_full, ld_patch.band_integral(a, b, xs_savg, ys_savg, tw, tp)))
        co["MNODE"].append(fit(host, ld_patch.band_integral(a, b, xs_nstep, ys_nstep, tw, tp)))
        # MPS-ATLAS T_step fitted only at the mu values Stagger has (mu sampling part of the grid difference)
        i_ms = ld_patch.band_integral(a, b, xs_nstep, ys_nstep, tw, tp)[mps_mu_subset]
        co["MNODE_STGmu"].append(fit(custom(w[:2], smu, it[:2, mps_mu_subset], direc), i_ms))
    co = {k: np.array(v) for k, v in co.items()}

    bias, bias_rp, win = make_bias(s, target)
    sig, clamp = sigmas(s, lo, hi, grid, det)
    own = inhouse_sigma(target, det, lo, hi) if grid == "sci" else np.full(lo.size, np.nan)
    pairs = {  # name: (truth, test)
        "N_vs_Tstep": ("T_step", "N"),
        "N_vs_Tlin": ("T_lin", "N"),
        "Ntp_vs_Tstep": ("T_step", "N_tp"),
        "Ntp_vs_Tlin": ("T_lin", "N_tp"),
        "FIX_vs_Tstep": ("T_step", "FIX"),
        "FIX_vs_Tlin": ("T_lin", "FIX"),
        "FIXtp_vs_Tlin": ("T_lin", "FIX_tp"),
        "Tlin_vs_Tstep": ("T_step", "T_lin"),
        "stgavgN_vs_STG": ("STG", "STGAVG_N"),
        "stgavgFIX_vs_STG": ("STG", "STGAVG_FIX"),
        "stgavgSTEP_vs_STG": ("STG", "STGAVG_STEP"),
        "grid_MNODE_vs_STG": ("STG", "MNODE"),
        "grid_mu_MNODEatSTGmu_vs_MNODE": ("MNODE", "MNODE_STGmu"),
        "teff_Tstep_vs_MNODE": ("MNODE", "T_step"),
        "host_Tstep_vs_STG": ("STG", "T_step"),
    }
    rows = []
    res = {k: np.array([bias(co[t][i], co[x][i]) for i in range(lo.size)]) for k, (t, x) in pairs.items()}
    res["N_vs_Tstep_rponly"] = np.array([bias_rp(co["T_step"][i], co["N"][i]) for i in range(lo.size)])
    res["stgavgN_vs_STG_rponly"] = np.array([bias_rp(co["STG"][i], co["STGAVG_N"][i]) for i in range(lo.size)])
    n_tp = np.array([np.sum((tw > a) & (tw < b)) for a, b in zip(la, ha)])
    n_rows = np.array([np.sum((w > a) & (w < b)) for a, b in zip(la, ha)])
    # fraction of the band ExoTiC-LD integrates
    frac = []
    for a, b in zip(la, ha):
        ts, ws = tw[(tw > a) & (tw < b)], w[(w > a) & (w < b)]
        if ts.size < 2 or ws.size < 2:
            frac.append(
                np.nan
                if ts.size < 2 and ws.size < 2
                else ((ts[-1] - ts[0]) if ts.size >= 2 else (ws[-1] - ws[0])) / (b - a)
            )
        else:
            frac.append(max(0.0, min(ts[-1], ws[-1]) - max(ts[0], ws[0])) / (b - a))
    for i in range(lo.size):
        r = dict(
            mode=s["mode"],
            target=target,
            det=det,
            grid=grid,
            lo_um=lo[i],
            hi_um=hi[i],
            n_tp=n_tp[i],
            n_rows=n_rows[i],
            frac_used=frac[i],
            sigma_pub_ppm=sig[i],
            sigma_clamped=bool(clamp[i]),
            sigma_inhouse_ppm=own[i],
            node=str(node_star),
            win0=win[0],
            win1=win[1],
        )
        r.update({k: v[i] for k, v in res.items()})
        r.update({f"u1_{k}": co[k][i, 0] for k in ("N", "T_step", "T_lin", "FIX", "STG")})
        r.update({f"u2_{k}": co[k][i, 1] for k in ("N", "T_step", "T_lin", "FIX", "STG")})
        rows.append(r)
    return rows


def main():
    """Run every SOSS and MIRI LRS case (or the modes and target filter given) and write the table."""
    out, nproc = sys.argv[1], int(sys.argv[2])
    filt = sys.argv[3] if len(sys.argv) > 3 else ""
    modes = sys.argv[4].split(",") if len(sys.argv) > 4 else ("SOSS", "MIRI_LRS")
    targets = reduce.load_targets()
    cases = []
    for t, v in targets.items():
        if not isinstance(v, dict) or v.get("mode") not in modes or filt not in t:
            continue
        for det in (k for k, d in v.items() if isinstance(d, dict)):
            s = reduce.load_settings(t, det)
            grids = ("sci", "pub") if s["pub_file"] and not s["not_compared"] else ("sci",)
            cases += [(t, det, g) for g in grids]
    with Pool(nproc) as pool:
        res = pool.map(run_case, cases, chunksize=1)
    pd.DataFrame([r for rr in res for r in rr]).to_csv(out, index=False)
    print("WROTE", out, sum(len(r) for r in res))


if __name__ == "__main__":
    main()
