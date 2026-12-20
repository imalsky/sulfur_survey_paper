"""SOSS and MIRI LRS science bins: the driver's step integration against the same-model truth and against Stagger.

usage: soss_miri_step.py OUT_CSV NPROC [TARGET_FILTER]   (Eureka! Python -E -s, OMP_NUM_THREADS=1)

Reuses soss_ld_check.py beside it (settings, depth bias with c0 and c1 free over the exposure window,
errors). Arms, each through StellarLimbDarkening.compute_quadratic_ld_coeffs:
  A     ExoTiC-LD 3.2.1 as shipped
  B     the earlier linear repair (linear_repair.py: rows as points, linear, whole band)
  STEP  the driver's repair (code/reduction_pipeline/ld_repairs.py: rows held over Kurucz intervals, whole band)
Truths: T_step (the SOSS study's: host rows held over intervals anchored at 9000.001 A, exact) for the host model;
STG (nearest Stagger node, full resolution, exact) for Stagger averaged over the driver's intervals over the whole
stretch from the anchor to past the bins. MID: Stagger averaged over midpoint intervals and held over them (exact).
"""

import importlib.util
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening
from exotic_ld.ld_grids import StellarGrids  # noqa: F401  (soss_ld_check needs it importable)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ld_patch  # noqa: E402
import soss_ld_check as chk  # noqa: E402

SHIPPED = ld_patch.SHIPPED
PAD_AA = 2000.0


def _grab(module):
    StellarLimbDarkening._integrate_I_mu = SHIPPED
    module.repair_ld_integration()
    f = StellarLimbDarkening._integrate_I_mu
    StellarLimbDarkening._integrate_I_mu = SHIPPED
    return f


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


STEP = _grab(chk.ld_repairs)
LINEAR = _grab(_load("linear_repair", HERE / "linear_repair.py"))
ARMS = {"A": SHIPPED, "B": LINEAR, "STEP": STEP}


def average(sw, si, edges):
    """Mean of the model rows in each interval between consecutive edges (A)."""
    return np.array([si[(sw >= a) & (sw < b)].mean(axis=0) for a, b in zip(edges[:-1], edges[1:], strict=True)])


def run_case(case):
    """Every arm and truth on the science bins of one target and detector, as depth errors (ppm)."""
    target, det = case
    s = chk.reduce.load_settings(target, det)
    direc, mode = s["exotic_ld_direc"], s["ld_mode"]
    star = (float(s["feh"]), int(float(s["teff"])), float(s["logg"]))
    lo, hi = chk.reduce.bin_edges(s["sci_bins"])
    keep = chk.reduce.in_fit_band(s["fit_band_um"], lo, hi)
    lo, hi = lo[keep], hi[keep]
    la, ha = lo * chk.AA, hi * chk.AA

    w, mus, it = chk.prefetch_ld.interpolated_model(direc, chk.reduce.LD_GRID, *star)
    edges = ld_patch.interval_edges(w, chk.ANCHOR)
    xs_step, ys_step = ld_patch.step_sampled(w, it, edges, la.min() - PAD_AA, ha.max() + PAD_AA)

    st = StellarLimbDarkening(*star, "stagger", direc, verbose=0)
    sw, smu, si = st.stellar_wavelengths.astype(float), st.mus.astype(float), st.stellar_intensities.astype(float)
    tw, tp = st._read_sensitivity_data(mode)
    e_drv = ld_patch.interval_edges(w, chk.ld_repairs.LD_ROW_EDGE_AA)
    k = np.flatnonzero((w > min(chk.ld_repairs.LD_ROW_EDGE_AA, la.min()) - PAD_AA) & (w < ha.max() + PAD_AA))
    ek, rk = e_drv[np.r_[k, k[-1] + 1]], w[k]
    if not np.all((ek[:-1] < rk) & (rk < ek[1:])):
        raise RuntimeError(f"{target}: driver edges do not bracket the rows in the span")
    s_avg = average(sw, si, ek)
    near = (w > la.min() - PAD_AA) & (w < ha.max() + PAD_AA)
    rm = w[near]
    em = np.concatenate([[1.5 * rm[0] - 0.5 * rm[1]], 0.5 * (rm[:-1] + rm[1:]), [1.5 * rm[-1] - 0.5 * rm[-2]]])
    xs_mid, ys_mid = ld_patch.step_sampled(rm, average(sw, si, em), em, la.min() - PAD_AA, ha.max() + PAD_AA)

    host = chk.custom(w, mus, it, direc)
    s_avgm = chk.custom(rk, smu, s_avg, direc)
    s_full = chk.custom(sw, smu, si, direc)
    co = {n: [] for n in ("T_step", "STG", "MID", *[f"host_{a}" for a in ARMS], *[f"stg_{a}" for a in ARMS])}
    for a, b in zip(la, ha, strict=True):
        for name, f in ARMS.items():
            StellarLimbDarkening._integrate_I_mu = f
            co[f"host_{name}"].append(host.compute_quadratic_ld_coeffs([a, b], mode, mu_min=chk.MU_MIN))
            co[f"stg_{name}"].append(s_avgm.compute_quadratic_ld_coeffs([a, b], mode, mu_min=chk.MU_MIN))
        StellarLimbDarkening._integrate_I_mu = SHIPPED
        co["T_step"].append(chk.fit(host, ld_patch.band_integral(a, b, xs_step, ys_step, tw, tp)))
        co["STG"].append(chk.fit(s_full, ld_patch.band_integral(a, b, sw, si, tw, tp)))
        co["MID"].append(chk.fit(s_full, ld_patch.band_integral(a, b, xs_mid, ys_mid, tw, tp)))
    co = {kk: np.array(v) for kk, v in co.items()}

    bias, _, win = chk.make_bias(s, target)
    sig, clamp = chk.sigmas(s, lo, hi, "sci", det)
    own = chk.inhouse_sigma(target, det, lo, hi)
    pairs = {f"host_{a}_vs_Tstep": ("T_step", f"host_{a}") for a in ARMS}
    pairs |= {f"stg_{a}_vs_STG": ("STG", f"stg_{a}") for a in ARMS}
    pairs["stg_MID_vs_STG"] = ("STG", "MID")
    res = {kk: np.array([bias(co[t][i], co[x][i]) for i in range(lo.size)]) for kk, (t, x) in pairs.items()}
    rows = []
    for i in range(lo.size):
        r = {
            "mode": s["mode"],
            "target": target,
            "det": det,
            "lo_um": lo[i],
            "hi_um": hi[i],
            "sigma_pub_ppm": sig[i],
            "sigma_clamped": bool(clamp[i]),
            "sigma_inhouse_ppm": own[i],
        }
        r.update({kk: v[i] for kk, v in res.items()})
        rows.append(r)
    return rows


def summarize(d):
    """Print the largest error of each pair per mode, in ppm and in bin errors."""
    d["sig"] = d.sigma_inhouse_ppm.fillna(d.sigma_pub_ppm)
    d["mid"] = 0.5 * (d.lo_um + d.hi_um)
    cols = [c for c in d.columns if c.endswith(("_vs_Tstep", "_vs_STG"))]
    for mode, g in d.groupby("mode", sort=False):
        print(f"\n=== {mode} sci ({len(g)} bins)")
        for c in cols:
            r = g[c] / g.sig
            i, j = r.abs().idxmax(), g[c].abs().idxmax()
            print(
                f"{c:22s} max|ppm| {g[c].abs().max():7.2f} (at {g.mid[j]:.4f} {g.target[j]} {g.det[j]}) | "
                f"worst ratio {r[i]:+.3f} ({g[c][i]:+.2f}/{g.sig[i]:.0f} ppm at {g.mid[i]:.4f} {g.target[i]} "
                f"{g.det[i]}) | bins>=0.1: {int((r.abs() >= 0.1).sum())}/{len(g)}"
            )


def main():
    """Run every SOSS and MIRI LRS case and write the table."""
    out, nproc = sys.argv[1], int(sys.argv[2])
    filt = sys.argv[3] if len(sys.argv) > 3 else ""
    cases = []
    for t, v in chk.reduce.load_targets().items():
        if isinstance(v, dict) and v.get("mode") in ("SOSS", "MIRI_LRS") and filt in t:
            cases += [(t, det) for det, dv in v.items() if isinstance(dv, dict)]
    with Pool(nproc) as pool:
        res = pool.map(run_case, cases, chunksize=1)
    d = pd.DataFrame([r for rr in res for r in rr])
    d.to_csv(out, index=False)
    print("WROTE", out, len(d), "cases", cases)
    summarize(d)


if __name__ == "__main__":
    main()
