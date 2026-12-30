"""Transit-depth bias from fixing quadratic limb darkening to one grid when the star follows another.

usage: taskset -c 38 <eureka python> -E -s bias.py  (reads coeffs_*.csv; writes bias.csv, bias_bins.csv, bias.log)

Per bin: a noise-free batman light curve with the truth coefficients, on the visit's window (survey_setup.window)
and the catalogue orbit, is fitted by least squares with the test coefficients fixed, Rp/R* and a linear baseline
free, orbit fixed. Bias = fitted minus true depth, ppm. Tilt = last bin minus first bin of the mode. Option (d)
("fit_u1") frees u1 with u2 held at the test value; its depth-error inflation is sqrt of the (Rp, Rp) element of
the linearised covariance with u1 free over that with it fixed. WASP-80b is also run against its baseline's own
coefficients (Kipping q1, q2 files of Zenodo 25105532, converted as Eureka! AstroModel.py:279-285), and with an
orbit refitted to the white light first (a/R*, inc free, as white_fit.py does: beyond the specified method).
"""

# ruff: noqa: T201 - a script: it reports by printing

import csv
from pathlib import Path

import batman
import numpy as np
import pandas as pd
from astropy.io import ascii as ap_ascii
from scipy.optimize import least_squares
from survey_setup import INHOUSE, MIRI_BIN_UM, OUT, PAPER, R_BIN, VISITS, Star, stars, window

CADENCE_S = 30.0  # sampling of the noise-free light curves, s: the bias does not depend on it
SEC_PER_DAY = 86400.0
PPM = 1e6
RAW = PAPER / "records/published_spectra/raw"
W80 = RAW / "zenodo_25105532_WASP-80b_NIRCam_MIRI_ecf/unpacked/final_EurekaResults/final_EurekaResults"
W80_LD = {
    "F322W2_native": W80 / "F322W2_ECFs/F322W2_PolyShiftedOnlyq1_MPS2_Kipping2013_1p5.txt",
    "F444W_native": W80 / "F444W_ECFs/F444W_PolyShiftedOnlyq1_MPS2_Kipping2013_1p5.txt",
    "MIRI_native": W80 / "LRS_ECFs/LRS_PolyShiftedOnlyq1_MPS2_Kipping2013_dl025.txt",
}
REF = "mps1_tri"
# (test, truth): the survey's Stagger against the reference; the other grids against it (the spread); the split of
# the Stagger offset into node distance and 1D/3D physics; option (b)'s change for a star Stagger covers.
COMPARISONS = [
    ("stagger", REF),
    ("kurucz", REF),
    ("mps2", REF),
    ("mps1", REF),
    ("kurucz_tri", REF),
    ("mps2_tri", REF),
    ("mps1_at_stagger_node", REF),
    ("stagger", "mps1_at_stagger_node"),
    ("mps1", "stagger"),
    ("mps2", "stagger"),
]
# Typical bin error: in-house R = 100 spectra, else one published spectrum per visit (file under RAW, depth column).
INHOUSE_SPEC = {
    ("WASP-39b", "G395H"),
    ("HAT-P-26b", "G395H"),
    ("TOI-1130b", "G395H"),
    ("WASP-15b", "G395H"),
    ("WASP-96b", "G395H"),
    ("HAT-P-12b", "G395M"),
}
PUBLISHED = {
    ("WASP-39b", "F322W2"): "WASP-39b/WASP_39_b_3.11466_5502_1.tbl",
    ("WASP-39b", "PRISM"): "WASP-39b/WASP_39_b_3.11466_5502_6.tbl",
    ("WASP-39b", "SOSS1"): "WASP-39b/WASP_39_b_3.11466_5502_2.tbl",
    ("WASP-39b", "SOSS2"): "WASP-39b/WASP_39_b_3.11466_5502_3.tbl",
    ("WASP-39b", "MIRI"): "WASP-39b/WASP_39_b_3.11466_5352_1.tbl",
    ("WASP-94Ab", "G395H"): "WASP-94Ab/WASP_94_A_b_3.11708_5700_1.tbl",
    ("WASP-94Ab", "SOSS1"): "WASP-94Ab/WASP_94_A_b_3.11708_6047_1.tbl",
    ("HD 209458b", "F322W2"): "HD209458b/HD_209458_b_3.11218_5413_50.tbl",
    ("HD 209458b", "F444W"): "HD209458b/HD_209458_b_3.11218_5413_50.tbl",
    ("HD 209458b", "MIRI"): "HD209458b/hd209_ExoTiC_tree_four_leaf_spectra.txt",
    ("HD 189733b", "F322W2"): "HD189733b/HD_189733_b_3.11185_5430_1.tbl",
    ("HD 189733b", "F444W"): "HD189733b/HD_189733_b_3.11185_5430_1.tbl",
    ("HAT-P-12b", "SOSS1"): "HAT-P-12b/HAT_P_12_b_3.10993_6155_3.tbl",
    ("HAT-P-12b", "SOSS2"): "HAT-P-12b/HAT_P_12_b_3.10993_6155_3.tbl",
    ("HAT-P-12b", "MIRI"): "HAT-P-12b/HAT_P_12_b_3.10993_6155_2.tbl",
    ("HAT-P-30b", "G395H"): "HAT-P-30b/HAT_P_30_b_3.11015_6098_1.tbl",
    ("WASP-166b", "G395M"): "WASP-166b/WASP_166_b_3.12399_5951_3.tbl",
    ("WASP-166b", "SOSS1"): "WASP-166b/WASP_166_b_3.12399_5951_1.tbl",
    ("WASP-96b", "SOSS1"): "WASP-96b/WASP_96_b_3.11667_5310_1.tbl",
    ("WASP-96b", "SOSS2"): "WASP-96b/WASP_96_b_3.11667_5310_1.tbl",
    ("TOI-1130b", "SOSS1"): "TOI-1130b/TOI_1130_b_3.12513_6013_1.tbl",
    ("NGTS-2b", "G395H"): "NGTS-2b/NGTS_2_b_3.12216_6018_1.tbl",
    ("WASP-80b", "F322W2"): str(W80 / "EurekaSpectra/Bell_WASP80b_F322W2_dl015_Bell_v2.dat"),
    ("WASP-80b", "F444W"): str(W80 / "EurekaSpectra/Bell_WASP80b_F444W_dl015_Bell_v2.dat"),
    ("WASP-80b", "MIRI"): str(W80 / "EurekaSpectra/Bell_WASP80b_LRS_spot.txt"),
}
BANDS = {
    "F322W2": (2.45, 3.95),
    "F444W": (3.89, 5.045),
    "MIRI": (5.0, 10.0),
    "G395H": (2.76, 5.16),
    "G395M": (2.88, 5.15),
    "PRISM": (0.6, 5.3),
    "SOSS1": (0.85, 2.81),
    "SOSS2": (0.63, 0.85),
}
MIN_POINTS = 3  # fewer published bins inside the band than this: no typical error


class Transit:
    """batman quadratic transit times a linear baseline, on one visit's times."""

    def __init__(self, s: Star, t_days: np.ndarray) -> None:
        self.t = t_days
        self.p = batman.TransitParams()
        self.p.t0, self.p.per, self.p.rp, self.p.a, self.p.inc = 0.0, s.period, s.rp, s.a_rs, s.inc
        self.p.ecc, self.p.w, self.p.limb_dark, self.p.u = 0.0, 90.0, "quadratic", [0.1, 0.1]
        self.m = batman.TransitModel(self.p, t_days)

    def flux(
        self,
        rp: float,
        u: tuple[float, float],
        c0: float = 1.0,
        c1: float = 0.0,
        a: float | None = None,
        inc: float | None = None,
    ) -> np.ndarray:
        """Return the relative flux; a/R* and inc replace the catalogue orbit when given."""
        self.p.rp, self.p.u = rp, list(u)
        a0, i0 = self.p.a, self.p.inc
        if a is not None:
            self.p.a, self.p.inc = a, inc  # light_curve recomputes the positions when a or inc change
        out = self.m.light_curve(self.p)
        self.p.a, self.p.inc = a0, i0
        return out * (c0 + c1 * self.t)


def fit_depth(
    tr: Transit,
    data: np.ndarray,
    u: tuple[float, float],
    rp0: float,
    free_u1: bool = False,
    orbit: tuple[float, float] | None = None,
) -> float:
    """Return the fitted depth (Rp/R*)^2 with u fixed (or u1 free) and the orbit fixed."""
    a, inc = orbit or (None, None)

    def resid(x: np.ndarray) -> np.ndarray:
        uu = (x[3], u[1]) if free_u1 else u
        return tr.flux(x[0], uu, x[1], x[2], a, inc) - data

    x0 = [rp0, 1.0, 0.0] + ([u[0]] if free_u1 else [])
    r = least_squares(
        resid, x0, x_scale=[0.01, 1e-3, 1e-3] + ([0.1] if free_u1 else []), xtol=1e-14, ftol=1e-14, gtol=1e-14
    )
    if not r.success:
        raise RuntimeError(f"fit did not converge: {r.message}")
    return float(r.x[0] ** 2)


def inflation(tr: Transit, rp: float, u: tuple[float, float]) -> float:
    """Return sigma(depth) with u1 free over sigma(depth) with it fixed, white noise, linearised."""
    x = np.array([rp, 1.0, 0.0, u[0]])
    h = np.array([1e-6, 1e-7, 1e-7, 1e-5])
    jac = np.empty((len(tr.t), 4))
    for k in range(4):
        xp, xm = x.copy(), x.copy()
        xp[k] += h[k]
        xm[k] -= h[k]
        jac[:, k] = (tr.flux(xp[0], (xp[3], u[1]), xp[1], xp[2]) - tr.flux(xm[0], (xm[3], u[1]), xm[1], xm[2])) / (
            2 * h[k]
        )
    free = np.linalg.inv(jac.T @ jac)[0, 0]
    fixed = np.linalg.inv(jac[:, :3].T @ jac[:, :3])[0, 0]
    return float(np.sqrt(free / fixed))


def fit_white_orbit(tr: Transit, data: np.ndarray, u: tuple[float, float], s: Star) -> tuple[float, float]:
    """Return (a/R*, inc) fitted to a white light curve with u fixed and Rp/R*, baseline free."""

    def resid(x: np.ndarray) -> np.ndarray:
        return tr.flux(x[0], u, x[1], x[2], x[3], x[4]) - data

    r = least_squares(
        resid,
        [s.rp, 1.0, 0.0, s.a_rs, s.inc],
        x_scale=[0.01, 1e-3, 1e-3, 0.1, 0.1],
        bounds=([0, 0.5, -1, 1, 70], [1, 2, 1, 100, 90]),
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    )
    return float(r.x[3]), float(r.x[4])


def typical_error(planet: str, mode: str, native: bool = False) -> tuple[float, str]:
    """Return the median depth error (ppm) scaled to this script's bins (unscaled if native), and its source."""
    lo, hi = BANDS[mode]
    if (planet, mode) in INHOUSE_SPEC:
        files = sorted((INHOUSE / planet.replace(" ", "") / "spectrum").glob(f"{mode}_*_R100.csv"))
        d = pd.concat([pd.read_csv(f) for f in files])
        err = 2 * d["rp/rs"] * (d["rp/rs_err_low"] + d["rp/rs_err_hih"]) / 2 * PPM
        return float(np.median(err)), "in-house R100 " + "+".join(f.name for f in files)
    if (planet, mode) not in PUBLISHED:
        return np.nan, ""
    path = Path(PUBLISHED[planet, mode])
    path = path if path.is_absolute() else RAW / path
    if path.suffix == ".tbl":
        t = ap_ascii.read(path, format="ipac")
        wl = np.asarray(t["CENTRALWAVELNG"], float)
        if np.ma.is_masked(t["PL_TRANDEPERR1"][0]):
            err = 2 * np.asarray(t["PL_RATROR"], float) * np.asarray(t["PL_RATRORERR1"], float) * PPM
        else:
            err = np.asarray(t["PL_TRANDEPERR1"], float) * 1e-2 * PPM
    elif path.name.startswith("hd209"):
        a = np.loadtxt(path, skiprows=1)
        wl, err = a[:, 0], a[:, 6] * PPM  # leaf 3, the paper's main spectrum (its ReadMe)
    else:
        a = np.loadtxt(path, comments=("#", "w"))
        wl, err = a[:, 0], a[:, 3] * PPM
    keep = (wl >= lo) & (wl <= hi)
    if keep.sum() < MIN_POINTS:
        return np.nan, ""
    order = np.argsort(wl)
    wl, err, keep = wl[order], err[order], keep[order]
    width = np.gradient(wl)  # published bin spacing, um (BANDWIDTH is half or full width by file)
    target = width if native else (MIRI_BIN_UM if mode == "MIRI" else wl / R_BIN)
    scaled = err * np.sqrt(width / target)  # white-noise scaling to this script's bins (an assumption)
    return float(np.median(scaled[keep])), f"{path.name} (median R {np.median(wl[keep] / width[keep]):.0f})"


def baseline_coeffs(mode: str) -> np.ndarray:
    """Return the WASP-80b baseline's (u1, u2) per native bin, from its Kipping (q1, q2) file."""
    q = np.loadtxt(W80_LD[mode])
    return np.column_stack([2 * np.sqrt(q[:, 0]) * q[:, 1], np.sqrt(q[:, 0]) * (1 - 2 * q[:, 1])])


def summarise(bins: list[float], err: float) -> dict[str, float]:
    """Return mean, tilt and largest bin bias (ppm), and each over the bin error."""
    b = np.asarray(bins)
    big = b[np.argmax(np.abs(b))]
    out = {"mean_bias_ppm": b.mean(), "tilt_ppm": b[-1] - b[0], "max_bin_bias_ppm": big, "bin_err_ppm": err}
    out |= {"mean_over_err": b.mean() / err, "tilt_over_err": (b[-1] - b[0]) / err, "max_over_err": big / err}
    return {k: round(float(v), 3) for k, v in out.items()}


def main() -> None:
    """Run every comparison and write the tables."""
    c = pd.concat([pd.read_csv(f) for f in sorted(OUT.glob("coeffs_*.csv"))])
    allstars = stars()
    tr0 = Transit(allstars["WASP-39b"], np.arange(-0.15, 0.15, CADENCE_S / SEC_PER_DAY))
    self_test = fit_depth(tr0, tr0.flux(0.1457, (0.1, 0.2)), (0.1, 0.2), 0.14) - 0.1457**2
    print(f"self-test (truth and fit with the same coefficients): {self_test * PPM:.2e} ppm")
    if abs(self_test * PPM) > 0.01:
        raise RuntimeError("self-test failed")
    summary, perbin = [], []
    for planet, s in allstars.items():
        visits = list(VISITS[planet])
        if planet == "WASP-80b":
            visits += [(m + "_native", p, o) for m, p, o in VISITS[planet]]
        for mode, prog, obs in visits:
            base = mode.removesuffix("_native")
            w = window(planet, base, prog, obs)
            tr = Transit(s, np.arange(w.start_h, w.end_h, CADENCE_S / 3600.0) / 24.0)
            q = c[(c.planet == planet) & (c["mode"] == mode)]
            spec = q[q["bin"] >= 0].sort_values(["segment", "bin"])
            err, src = typical_error(planet, base, native=mode.endswith("_native"))
            print(
                f"{planet} {mode} {prog}/{obs}: {w.note}, {w.start_h:+.2f} to {w.end_h:+.2f} h; error {err:.1f} "
                f"ppm from {src or 'none'}",
                flush=True,
            )

            def u_of(variant: str, spec: pd.DataFrame = spec) -> np.ndarray:
                return spec[spec.variant == variant][["u1", "u2"]].to_numpy()

            if mode.endswith("_native"):
                comps = [
                    ("stagger", "baseline"),
                    ("mps2", "baseline"),
                    ("mps1_tri", "baseline"),
                    ("fit_u1", "baseline"),
                ]
                comps += [("stagger", REF)]
            else:
                comps = [*COMPARISONS, ("fit_u1", REF)]
            for test, truth in comps:
                ut = baseline_coeffs(mode) if truth == "baseline" else u_of(truth)
                uf = u_of("stagger" if test == "fit_u1" else test)
                wl = spec[spec.variant == "stagger"][["lo_um", "hi_um"]].to_numpy().mean(axis=1)
                if len(ut) != len(uf):
                    raise ValueError(f"{planet} {mode}: {len(ut)} truth bins against {len(uf)} test bins")
                bins, infl = [], []
                for k in range(len(ut)):
                    data = tr.flux(s.rp, tuple(ut[k]))
                    d = fit_depth(tr, data, tuple(uf[k]), s.rp, free_u1=test == "fit_u1")
                    bins.append((d - s.rp**2) * PPM)
                    if test == "fit_u1":
                        infl.append(inflation(tr, s.rp, tuple(uf[k])))
                    perbin.append(
                        {
                            "planet": planet,
                            "mode": mode,
                            "test": test,
                            "truth": truth,
                            "wave_um": round(float(wl[k]), 5),
                            "bias_ppm": round(bins[-1], 3),
                        }
                    )
                row = {"planet": planet, "mode": mode, "test": test, "truth": truth, "n_bins": len(bins)}
                row |= summarise(bins, err) | {
                    "err_source": src,
                    "u1_free_err_inflation": round(float(np.mean(infl)), 3) if infl else "",
                }
                summary.append(row)
                print(
                    f"  {test:21s} vs {truth:21s} mean {row['mean_bias_ppm']:+8.1f} tilt {row['tilt_ppm']:+8.1f} "
                    f"max {row['max_bin_bias_ppm']:+8.1f} ppm; /err {row['mean_over_err']:+.2f} "
                    f"{row['tilt_over_err']:+.2f} {row['max_over_err']:+.2f}"
                    + (f"; inflation {row['u1_free_err_inflation']}" if infl else ""),
                    flush=True,
                )
            if planet == "WASP-80b" and not mode.endswith("_native"):
                white_refit(planet, mode, s, tr, q, summary, err)
    for name, rows in (("bias.csv", summary), ("bias_bins.csv", perbin)):
        with (OUT / name).open("w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
    print(f"wrote {len(summary)} summary rows, {len(perbin)} bin rows")


def white_refit(planet: str, mode: str, s: Star, tr: Transit, q: pd.DataFrame, summary: list[dict], err: float) -> None:
    """Stagger bias with the orbit first refitted to the white light, as the survey's white_fit.py does."""
    bins = []
    for seg in sorted(q.segment.unique()):
        qs = q[q.segment == seg]
        white = {
            v: tuple(qs[(qs["bin"] < 0) & (qs.variant == v)][["u1", "u2"]].to_numpy()[0]) for v in ("stagger", REF)
        }
        orbit = fit_white_orbit(tr, tr.flux(s.rp, white[REF]), white["stagger"], s)
        print(
            f"  white-light refit with Stagger (segment {seg}): a/R* {s.a_rs:.3f} -> {orbit[0]:.3f}, "
            f"inc {s.inc:.3f} -> {orbit[1]:.3f}"
        )
        sp = qs[qs["bin"] >= 0].sort_values("bin")
        for ut, uf in zip(
            sp[sp.variant == REF][["u1", "u2"]].to_numpy(),
            sp[sp.variant == "stagger"][["u1", "u2"]].to_numpy(),
            strict=True,
        ):
            d = fit_depth(tr, tr.flux(s.rp, tuple(ut)), tuple(uf), s.rp, orbit=orbit)
            bins.append((d - s.rp**2) * PPM)
    row = {"planet": planet, "mode": mode, "test": "stagger_white_orbit_refit", "truth": REF, "n_bins": len(bins)}
    row |= summarise(bins, err) | {"err_source": "", "u1_free_err_inflation": ""}
    summary.append(row)
    print(
        f"  stagger, orbit refit   vs {REF:21s} mean {row['mean_bias_ppm']:+8.1f} tilt {row['tilt_ppm']:+8.1f} "
        f"max {row['max_bin_bias_ppm']:+8.1f} ppm"
    )


if __name__ == "__main__":
    main()
