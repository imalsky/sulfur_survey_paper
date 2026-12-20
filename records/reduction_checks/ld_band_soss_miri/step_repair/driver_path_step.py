"""The driver's step limb darkening on every visit, grid and white band: refusals, and the depth move N -> FIX.

usage: driver_path_step.py OUT_CSV NPROC MODELS_DIR   (Eureka! Python -E -s -I, OMP_NUM_THREADS=1)

Each target and detector of targets.toml: Eureka! 1.4 generate_LD (with the mode's own throughput branch, so the
G395H and F444W extensions are in) with repair_ld_bands, as shipped (N) and with repair_ld_integration (FIX), on the
science grid, the published grid, and the white band (the science grid's span). Depth move: noise-free batman,
Rp, c0 and c1 free, orbit fixed, over +-0.15 d (the soss_ld_check fit on a symmetric window). Each host's model
is written to MODELS_DIR.
"""

import sys
from multiprocessing import Pool
from pathlib import Path
from types import SimpleNamespace

import batman
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "code" / "reduction_pipeline"))
import ld_repairs  # noqa: E402
import prefetch_ld  # noqa: E402
import reduce  # noqa: E402


def meta_for(s, lo, hi, model):
    """The Stage 4 meta Eureka!'s generate_LD reads, for one visit's bins and model."""
    m = s["mode"]
    if m == "MIRI_LRS":
        inst = {"inst": "miri", "filter": "LRS"}
    elif m == "SOSS":
        inst = {"inst": "niriss", "s4_order": s["s4_order"]}
    elif m in ("G395H", "G395M"):
        inst = {"inst": "nirspec", "filter": m}
    else:
        inst = {"inst": "nircam", "filter": m}
    return SimpleNamespace(
        exotic_ld_file=None,
        wave_low=list(lo),
        wave_hi=list(hi),
        nspecchan=len(lo),
        wave_min=float(lo.min()),
        wave_max=float(hi.max()),
        exotic_ld_grid="custom",
        custom_si_grid=str(model),
        exotic_ld_direc=s["exotic_ld_direc"],
        minmu=0.1,
        isplots_S4=0,
        verbose=False,
        **inst,
    )


def depth_move(s, u_ref, u_test):
    """Depth change (ppm) from fitting with u_test a light curve made with u_ref."""
    t = np.linspace(-0.15, 0.15, 2000)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.0, s["period"], s["rp_rs"], s["a_rs"], s["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u_ref)
    m = batman.TransitModel(p, t)
    truth = m.light_curve(p)

    def res(x):
        p.rp, p.u = x[0], list(u_test)
        return m.light_curve(p) * (x[1] + x[2] * t) - truth

    r = least_squares(res, [s["rp_rs"], 1.0, 0.0], xtol=1e-14, ftol=1e-14, gtol=1e-14, x_scale=[0.01, 1e-4, 1e-4])
    return (r.x[0] ** 2 - s["rp_rs"] ** 2) * 1e6


def run(case):
    """Shipped and repaired coefficients of one visit and detector on each grid, and the depth moves."""
    from eureka.S4_generate_lightcurves import generate_LD
    from exotic_ld import StellarLimbDarkening

    shipped = StellarLimbDarkening._integrate_I_mu
    target, det, models = case
    s = reduce.load_settings(target, det)
    star = (float(s["feh"]), int(float(s["teff"])), float(s["logg"]))
    model = Path(models) / f"{target}_{det}_all.txt"
    host = prefetch_ld.interpolated_model(s["exotic_ld_direc"], reduce.LD_GRID, *star)
    prefetch_ld.write_intensity_file(model, *host, "host")
    ld_repairs.repair_ld_bands()
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    log = SimpleNamespace(writelog=lambda *_a, **_k: None)
    grids = ["sci"] + (["pub"] if s["pub_file"] and not s["not_compared"] else [])
    rows = []
    for grid in grids + ["white"]:
        lo, hi = reduce.bin_edges(s["sci_bins"] if grid in ("sci", "white") else s["pub_file"])
        keep = reduce.in_fit_band(s["fit_band_um"], lo, hi) if s.get("fit_band_um") else np.ones(lo.size, bool)
        lo, hi = lo[keep], hi[keep]
        meta = meta_for(s, lo, hi, model)
        out = {}
        for name in ("N", "FIX"):
            StellarLimbDarkening._integrate_I_mu = shipped
            if name == "FIX":
                ld_repairs.repair_ld_integration()
            try:
                out[name] = generate_LD.exotic_ld(meta, spec, log, white=(grid == "white"))[1]
            except ValueError as e:
                out[name] = str(e)
        StellarLimbDarkening._integrate_I_mu = shipped
        if isinstance(out["FIX"], str) or isinstance(out["N"], str):
            rows.append(
                dict(
                    target=target,
                    det=det,
                    mode=s["mode"],
                    grid=grid,
                    nbins=lo.size,
                    refused=out["FIX"] if isinstance(out["FIX"], str) else "",
                    shipped_error=out["N"] if isinstance(out["N"], str) else "",
                )
            )
            continue
        n_use = 1 if grid == "white" else lo.size
        mv = np.array([depth_move(s, out["N"][k], out["FIX"][k]) for k in range(n_use)])
        k = int(np.argmax(np.abs(mv)))
        rows.append(
            dict(
                target=target,
                det=det,
                mode=s["mode"],
                grid=grid,
                nbins=n_use,
                refused="",
                shipped_error="",
                max_abs_move_ppm=abs(mv[k]),
                move_ppm=mv[k],
                at_um=0.5 * (lo[k] + hi[k]) if grid != "white" else np.nan,
                rms_move_ppm=float(np.sqrt(np.mean(mv**2))),
                max_du1=float(np.abs(out["N"][:n_use, 0] - out["FIX"][:n_use, 0]).max()),
            )
        )
    return rows


def main():
    """Run every visit of targets.toml and write the table."""
    out, nproc, models = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    Path(models).mkdir(exist_ok=True)
    targets = reduce.load_targets()
    cases = [
        (t, det, models)
        for t, v in targets.items()
        if isinstance(v, dict) and "mode" in v
        for det in (k for k, d in v.items() if isinstance(d, dict))
    ]
    with Pool(nproc) as pool:
        res = pool.map(run, cases, chunksize=1)
    df = pd.DataFrame([r for rr in res for r in rr])
    df.to_csv(out, index=False)
    print(df.to_string())


if __name__ == "__main__":
    main()
