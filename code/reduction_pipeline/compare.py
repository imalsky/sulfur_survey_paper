"""Write the science spectra of one target and compute the pass bar against its published spectrum.

usage: compare.py TARGET

Science spectra (Stage 5 on the science grid) go to TARGET/spectrum/<mode>_<DET>_R100.csv in the vulcan-retrieval
survey format. The pass bar uses the second Stage 4-5 pass on the published bin edges, so every compared bin is the
same wavelength range in both spectra. Those bins are fitted here by least squares (least_squares_fit.py), or by Stage
5's sampler on a detector with an exponential ramp; without a ramp the science bins are fitted both ways, and a
sampled spectrum that disagrees with its best fit is refused (`check_science_fit`). Only bins inside the mode's
`fit_band_um` (targets.toml) are compared (the criteria are in `group_bar`). A published bin inside the fit band that
the visit's mask (`masked_wavelengths_um`) left without a fit is refused, unless the visit's `pass_bar_excluded_um`
lists it with a source. A detector with a `not_compared` reason (targets.toml) has its science spectrum written and no
published grid or pass bar; compare.json lists it with the reason and its file, which the spec builder refuses, and a
target must have at least one compared detector. Writes TARGET/compare.json and TARGET/compare.png, then exits
with code 3 if any group fails. compare.json records the Stage 1-3 revision of the spectra, which the retrieval spec
builder checks against the driver's.
"""

import glob
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.expanduser("~/.claude/skills/scientific-plotting"))
from least_squares_fit import fit_channels
from reduce import (
    CHAIN_GATED,
    MIN_CHAIN_OVER_TAU,
    PAPER,
    RAMP_RATE_MAX,
    RAMP_RATE_MIN,
    STAGE3_COMPLETE,
    chain_over_tau,
    check_baseline,
    detectors,
    in_fit_band,
    lc_file,
    load_settings,
    needs_sampler,
    newest_dir,
    revision_of,
    topdir_of,
)
from sciplot import INK, MS, RED, legend, panels
from white_fit import PRIOR_EDGE_FRAC

PPM = 1e6
FAILED_BAR = 3  # exit code when a group fails; any other error ends with Python's 1
MEDIAN_ABS_LIMIT = 0.5
FRACTION_2SIGMA_LIMIT = 0.05
ERROR_RATIO_RANGE = (0.7, 1.4)
SLOPE_SIGMA_LIMIT = 3.0  # in the slope's error scaled by the scatter about the line
MIN_BINS_FOR_SLOPE = 4  # fewer leave under two degrees of freedom for the scatter about a line
EDGE_TOL_UM = 1e-5
# Sampled against least-squares science fits (extensive_methods.md "Accepting a spectrum"): on the 41 detectors with no
# ramp a channel differs by at most 0.09 of its error, the spectrum's slope by at most 0.10 of its own, and the errors
# by a factor of 0.977-1.039 (least squares over sampled), so a difference past these is a failed fit.
MAX_FIT_SHIFT_SIGMA = 0.25
MAX_FIT_SLOPE_SIGMA = 0.25
FIT_ERROR_RATIO_RANGE = (0.9, 1.1)


def fitted_rp(topdir, det: str, variant: str, nwalkers: int, nkept: int) -> pd.DataFrame:
    """Return per channel the Rp/R* median, its 16th/84th percentile distances and the chain lengths, in channel order.

    A channel whose ramp rate r1 sits at its prior bound is refused, by the white-light fit's rule (white_fit.py).
    """
    files = glob.glob(str(topdir / det / f"Stage5_{variant}" / "chunk*" / "S5_*" / "*" / "S5_emcee_fitparams_ch*.csv"))
    stale = [f for f in files if os.path.getmtime(f) < os.path.getmtime(topdir / "orbit.json")]
    if stale:
        raise ValueError(
            f"{det} {variant}: {len(stale)} Stage 5 files are older than orbit.json, so from an earlier "
            f"run (first: {stale[0]}); move Stage5_{variant} aside and rerun Stage 5"
        )
    rows = []
    for f in files:
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        if "r1" in t.index:
            r1 = t.loc["r1", "50th"]
            if not np.isfinite(r1) or min(r1 - RAMP_RATE_MIN, RAMP_RATE_MAX - r1) < PRIOR_EDGE_FRAC * (
                RAMP_RATE_MAX - RAMP_RATE_MIN
            ):
                raise ValueError(
                    f"{det} {variant} channel {ch}: ramp rate r1 {r1:.2f} per day sits at its prior "
                    f"bound [{RAMP_RATE_MIN}, {RAMP_RATE_MAX}]"
                )
        rows.append(
            {
                "ch": ch,
                "rp": t.loc["rp", "50th"],
                "err_lo": t.loc["rp", "50th"] - t.loc["rp", "16th"],
                "err_hi": t.loc["rp", "84th"] - t.loc["rp", "50th"],
                "scatter_mult": t.loc["scatter_mult", "50th"],
                **chain_over_tau(
                    f.replace("fitparams", "samples").replace(".csv", ".h5"), nwalkers, nkept, CHAIN_GATED["channel"]
                )._asdict(),
            }
        )
    out = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
    edges = np.atleast_2d(np.loadtxt(topdir / det / f"bins_{variant}.txt"))
    if len(out) != len(edges) or not np.array_equal(out["ch"].to_numpy(), np.arange(len(edges))):
        raise ValueError(f"{det} {variant}: fitted channels {out['ch'].tolist()} do not match {len(edges)} bins")
    short = out[out["chain_over_tau"] < MIN_CHAIN_OVER_TAU]
    if len(short):
        raise ValueError(
            f"{det} {variant}: the chains of channels {short['ch'].tolist()} are under "
            f"{MIN_CHAIN_OVER_TAU:.0f} autocorrelation times of {sorted(set(short['slowest_gated']))} "
            f"long (shortest {short['chain_over_tau'].min():.0f}); raise nsteps in targets.toml"
        )
    out["wave_low"], out["wave_hig"] = edges[:, 0], edges[:, 1]
    return out


def chain_report(fits: pd.DataFrame) -> dict[str, object]:
    """Return the shortest gated chain over channels, the slowest ungated one with its channel, and every chain."""
    ungated = fits.dropna(subset=["ungated_chain_over_tau"])
    slow = None if ungated.empty else ungated.loc[ungated["ungated_chain_over_tau"].astype(float).idxmin()]
    return {
        "shortest_chain_over_tau": float(fits["chain_over_tau"].min()),
        "shortest_ungated_chain_over_tau": None if slow is None else float(slow["ungated_chain_over_tau"]),
        "slowest_ungated": None if slow is None else f"{slow['slowest_ungated']} (channel {slow['ch']})",
        "chain_over_tau_per_channel": [{"ch": int(r["ch"]), **r["per_parameter"]} for _, r in fits.iterrows()],
    }


def check_science_fit(det: str, sampled: pd.DataFrame, best: pd.DataFrame) -> dict[str, float]:
    """Refuse a sampled science spectrum that disagrees with the least-squares fits; return the largest differences.

    Each channel is checked on its own, and then the slope of the differences with wavelength: small errors that grow
    along the spectrum add up to a slope no single channel shows.
    """
    err = (0.5 * (sampled["err_lo"] + sampled["err_hi"])).to_numpy()
    shift = (sampled["rp"] - best["rp"]).to_numpy() / err
    ratio = best["err_lo"].to_numpy() / err
    lo, hi = FIT_ERROR_RATIO_RANGE
    agree = (np.abs(shift) <= MAX_FIT_SHIFT_SIGMA) & (ratio >= lo) & (ratio <= hi)
    if not agree.all():  # NaN compares false, so it is refused too
        bad = [
            f"{c} ({s:+.2f}, {r:.2f})"
            for c, s, r in zip(sampled["ch"], shift, ratio)
            if not (abs(s) <= MAX_FIT_SHIFT_SIGMA and lo <= r <= hi)
        ]
        raise ValueError(
            f"{det} sci: the sampled fits of channels {bad} (shift in errors, error ratio) differ from the "
            f"least-squares fits by more than {MAX_FIT_SHIFT_SIGMA} error or outside {FIT_ERROR_RATIO_RANGE}; look at "
            "those light curves and chains before using the spectrum"
        )
    wave = 0.5 * (best["wave_low"] + best["wave_hig"]).to_numpy()
    x = (wave - np.average(wave, weights=err**-2)) / err
    slope = float(x @ shift / np.sqrt(x @ x))  # weighted straight-line slope over its quoted error
    if not abs(slope) <= MAX_FIT_SLOPE_SIGMA:
        raise ValueError(
            f"{det} sci: the sampled spectrum tilts against its least-squares fits by {slope:+.2f} of the slope's own "
            f"error, more than {MAX_FIT_SLOPE_SIGMA}; look for a Stage 5 setting or chain that changes with wavelength"
        )
    return {
        "largest_shift_sigma": float(np.max(np.abs(shift))),
        "slope_sigma": slope,
        "error_ratio_min": float(ratio.min()),
        "error_ratio_max": float(ratio.max()),
    }


def write_science(topdir, det: str, mode: str, f: pd.DataFrame) -> str:
    """Write one detector's science spectrum from its fits; return the file name."""
    t = pd.DataFrame(
        {
            "wave": 0.5 * (f["wave_low"] + f["wave_hig"]),
            "wave_low": f["wave_low"],
            "wave_hig": f["wave_hig"],
            "rp/rs": f["rp"],
            "rp/rs_err_low": f["err_lo"],
            "rp/rs_err_hih": f["err_hi"],
        }
    )
    (topdir / "spectrum").mkdir(exist_ok=True)
    name = f"{mode}_{det.upper()}_R100.csv"
    t.to_csv(topdir / "spectrum" / name)
    return name


def group_bar(ours: pd.DataFrame, det: str, pub_file: str, band: list[float]) -> dict:
    """Compute the pass bar of one detector's fits on the bins inside the mode's fit band (`fit_band_um`).

    One constant depth offset (weighted mean of ours - published, weights 1/sigma^2) is removed first, with
    sigma = sqrt(our error^2 + published error^2) and resid = (ours - offset - published) / sigma. The group passes
    if the median |resid| < 0.5, the fraction |resid| > 2 is below 5 %, the median of our error / published error
    is inside [0.7, 1.4], and the slope of the weighted straight line of (ours - offset - published) against
    wavelength is within 3 of its estimated error. That error is the fit's times sqrt(chi-square per degree of
    freedom) about the line: both spectra come from the same photons, so sigma overstates the scatter of their
    difference. It is a screen: it assumes the errors of the difference are sigma times one common factor, and a
    difference that is correlated between neighbouring bins makes it too small.
    """
    ours = ours[in_fit_band(band, ours["wave_low"].to_numpy(), ours["wave_hig"].to_numpy())].reset_index(drop=True)
    pub = pd.read_csv(pub_file)
    idx = []
    for lo, hi in zip(ours["wave_low"], ours["wave_hig"]):
        m = np.flatnonzero((np.abs(pub["wave_low"] - lo) < EDGE_TOL_UM) & (np.abs(pub["wave_hig"] - hi) < EDGE_TOL_UM))
        if len(m) != 1:
            raise ValueError(f"{det}: our bin {lo}-{hi} um matches {len(m)} published bins")
        idx.append(m[0])
    dropped = pub.drop(index=idx)
    pub = pub.loc[idx].reset_index(drop=True)
    for col in ("rp/rs_err_low", "rp/rs_err_hih"):
        if (pub[col] < 0).any():
            raise ValueError(
                f"{pub_file}: {col} holds negative values; reference errors are magnitudes, so write "
                f"them positive in the reference table"
            )
    rp_pub = pub["rp/rs"].to_numpy()
    d_pub = rp_pub**2
    e_pub = 2 * rp_pub * 0.5 * (pub["rp/rs_err_low"].to_numpy() + pub["rp/rs_err_hih"].to_numpy())
    rp = ours["rp"].to_numpy()
    d_ours = rp**2
    e_ours = 2 * rp * 0.5 * (ours["err_lo"].to_numpy() + ours["err_hi"].to_numpy())
    for name, values, positive in (
        ("our depths", d_ours, False),
        ("published depths", d_pub, False),
        ("our errors", e_ours, True),
        ("published errors", e_pub, True),
    ):
        bad = np.flatnonzero(np.logical_not(np.isfinite(values)) | (positive & (values <= 0)))
        if len(bad):
            raise ValueError(
                f"{det}: {name} of bins {bad.tolist()} are not finite{' and positive' * positive} "
                f"(first: {values[bad[0]]}); correct the spectrum file before comparing"
            )
    sigma = np.hypot(e_ours, e_pub)
    w = 1.0 / sigma**2
    offset = float(np.sum(w * (d_ours - d_pub)) / np.sum(w))
    diff = d_ours - offset - d_pub
    resid = diff / sigma
    wave = 0.5 * (ours["wave_low"] + ours["wave_hig"]).to_numpy()
    if len(wave) < MIN_BINS_FOR_SLOPE:
        raise ValueError(
            f"{det}: {len(wave)} compared bins, and the slope check needs {MIN_BINS_FOR_SLOPE}; "
            "compare against a published spectrum with more bins"
        )
    x = wave - wave.mean()
    coef, cov = np.polyfit(x, diff, 1, w=1.0 / sigma, cov="unscaled")
    chi2_per_dof = float(np.sum(((diff - np.polyval(coef, x)) / sigma) ** 2) / (len(wave) - 2))
    if chi2_per_dof == 0:
        raise ValueError(
            f"{det}: our spectrum minus the published one is an exact straight line, so the two are "
            "one file; check that the published file is not a copy of ours"
        )
    slope_err_scaled = float(np.sqrt(cov[0, 0] * chi2_per_dof))
    slope_over_err = float(abs(coef[0]) / slope_err_scaled)
    med_abs = float(np.median(np.abs(resid)))
    frac2 = float(np.mean(np.abs(resid) > 2))
    ratio = float(np.median(e_ours / e_pub))
    checks = {
        "median_abs_resid_below_0.5": med_abs < MEDIAN_ABS_LIMIT,
        "fraction_beyond_2sigma_below_0.05": frac2 < FRACTION_2SIGMA_LIMIT,
        "error_ratio_in_0.7_1.4": ERROR_RATIO_RANGE[0] <= ratio <= ERROR_RATIO_RANGE[1],
        "slope_within_3_scaled_errors": slope_over_err <= SLOPE_SIGMA_LIMIT,
    }
    return {
        "n_bins": len(wave),
        "fit_band_um": band,
        "published_bins_not_compared_um": [
            [float(a), float(b)] for a, b in zip(dropped["wave_low"], dropped["wave_hig"])
        ],
        "offset_ppm": offset * PPM,
        "median_abs_resid_sigma": med_abs,
        "fraction_beyond_2sigma": frac2,
        "median_error_ratio_ours_over_published": ratio,
        "slope_ppm_per_um": float(coef[0] * PPM),
        "slope_err_ppm_per_um": float(np.sqrt(cov[0, 0]) * PPM),
        "slope_err_scaled_ppm_per_um": slope_err_scaled * PPM,
        "slope_over_scaled_err": slope_over_err,
        "chi2_per_dof_about_line": chi2_per_dof,
        "median_scatter_mult": float(np.median(ours["scatter_mult"])),
        "checks": checks,
        "pass": bool(all(checks.values())),
        "_fits": ours,
        "_plot": (wave, d_pub, e_pub, d_ours - offset, e_ours, resid),
    }


def check_masked_bins(target: str, s: dict, not_compared: list[list[float]]) -> None:
    """Refuse a published bin inside the fit band that has no fit and meets the visit's mask (`masked_wavelengths_um`).

    The mask drops a bin it covers, which would leave the bin out of every check of the pass bar unnoticed; only a
    bin inside a `pass_bar_excluded_um` range (targets.toml, with its source) may be missing.
    """
    if not not_compared or not s["masked_wavelengths_um"]:
        return
    lo, hi = np.asarray(not_compared, dtype=np.float64).T
    mask = np.asarray(s["masked_wavelengths_um"], dtype=np.float64).reshape(-1, 2)
    excl = np.asarray(s["pass_bar_excluded_um"], dtype=np.float64).reshape(-1, 2)
    meets = ((lo[:, None] < mask[:, 1]) & (hi[:, None] > mask[:, 0])).any(axis=1)
    excluded = ((lo[:, None] >= excl[:, 0] - EDGE_TOL_UM) & (hi[:, None] <= excl[:, 1] + EDGE_TOL_UM)).any(axis=1)
    bad = in_fit_band(s["fit_band_um"], lo, hi) & meets & np.logical_not(excluded)
    if bad.any():
        raise ValueError(
            f"{target} {s['detector']}: published bins {np.column_stack([lo, hi])[bad].tolist()} (um) "
            f"have no fit because masked_wavelengths_um {s['masked_wavelengths_um']} removed them; list "
            "them under pass_bar_excluded_um with a source, or narrow the mask"
        )


def stage3_revision(topdir, dets: list[str], compared: list[str], revision: int) -> int:
    """Return the Stage 1-3 revision of the fitted spectra.

    Raises when Stage 3 output is of another revision, or when a light curve or the orbit is older than the
    step it comes from: the fits would then belong to an earlier Stage 3 run. `fitted_rp` ties the fits to the
    orbit.
    """
    orbit_time = os.path.getmtime(topdir / "orbit.json")
    for det in dets:
        extracted = os.path.getmtime(topdir / newest_dir(topdir, det, "Stage3", revision) / STAGE3_COMPLETE)
        for variant in ("sci", "pub") if det in compared else ("sci",):
            binned = os.path.getmtime(lc_file(topdir, det, variant))
            if binned < extracted:
                raise ValueError(
                    f"{det} {variant}: the Stage 4 light curves are older than the newest Stage 3 run, "
                    "so from an earlier one; move the Stage 4-5 products aside and rerun from Stage 4"
                )
            if orbit_time < binned:
                raise ValueError(
                    f"{det} {variant}: orbit.json is older than the Stage 4 light curves; rerun the "
                    "white-light fit and Stage 5"
                )
    return revision


def check_white_sampler(s: dict, sampler: dict | None, det: str) -> None:
    """Refuse a white-light fit whose walkers, steps or burn-in differ from targets.toml's for this detector.

    orbit.json written before the sampler was saved per detector holds one flat entry for every detector.
    """
    if not sampler:
        raise ValueError(f"{det}: orbit.json records no white-light sampler; rerun white_fit.py")
    entry = sampler.get(det, sampler) if "nsteps" not in sampler else sampler
    wanted = {"nwalkers": s["nwalkers"], "nsteps": s["white_nsteps"] or s["nsteps"], "nburn": s["nburn"]}
    if any(entry.get(k) != v for k, v in wanted.items()):
        raise ValueError(
            f"{det}: the white-light fit ran { ({k: entry.get(k) for k in wanted}) }, targets.toml now "
            f"gives {wanted}; rerun white_fit.py and Stage 5"
        )


def main() -> None:
    """Write the science spectra and compare.json of the target on the command line; exit FAILED_BAR on a failed bar."""
    target = sys.argv[1]
    topdir = topdir_of(target)
    dets = detectors(target)
    for name in ("compare.json", "compare.png"):  # an earlier verdict must not stand beside new science files
        (topdir / name).unlink(missing_ok=True)
    settings = {det: load_settings(target, det) for det in dets}
    compared = [det for det in dets if not settings[det]["not_compared"]]
    if not compared:
        raise SystemExit(
            f"{target}: every detector has a not_compared reason in targets.toml, so nothing passes the "
            'bar; such a visit is accepted only by methods.md "Accepting a spectrum"'
        )
    orbit_record = json.loads((topdir / "orbit.json").read_text())
    orbit = orbit_record["detectors"]
    for det in dets:  # fits made under an earlier ramp rule are refused, as Stage 5 refuses them
        check_baseline(settings[det], orbit[det])
        check_white_sampler(settings[det], orbit_record.get("sampler"), det)
    science_chains: dict[str, dict[str, object]] = {}
    against_best_fit: dict[str, dict[str, float]] = {}
    out = {
        "target": target,
        "criterion": "per group after one constant offset: median |resid| < 0.5, fraction "
        "|resid| > 2 below 0.05, median error ratio in [0.7, 1.4], slope of the difference within 3 of its "
        "error scaled by the scatter about the line; sigma = quadrature sum of both errors",
        "orbit": {
            d: {k: v[k] for k in ("t0_bjd_tdb", "a_rs", "inc", "rp", "scatter_mult", "steps")} for d, v in orbit.items()
        },
        "stage3_revision": stage3_revision(topdir, dets, compared, revision_of(target)),
        "groups": {},
        "science_files": [],
        "science_chains": science_chains,
        "science_against_least_squares": against_best_fit,
        "not_compared": {},
    }
    for det, s in settings.items():
        nkept = s["nsteps"] - s["nburn"]
        fits = fitted_rp(topdir, det, "sci", s["nwalkers"], nkept)
        if not needs_sampler(s):
            against_best_fit[det] = check_science_fit(det, fits, fit_channels(s, topdir, "sci", orbit_record))
        name = write_science(topdir, det, s["mode"], fits)
        science_chains[det] = chain_report(fits)
        out["science_files"].append(name)
        if s["not_compared"]:
            out["not_compared"][det] = {"reason": s["not_compared"], "science_file": name}
    fig, axes = panels(2, len(compared))
    axes = np.asarray(axes).reshape(2, len(compared))
    for col, det in enumerate(compared):
        s = settings[det]
        sampled = needs_sampler(s)
        if sampled:
            fits = fitted_rp(topdir, det, "pub", s["nwalkers"], s["nsteps"] - s["nburn"])
        else:
            fits = fit_channels(s, topdir, "pub", orbit_record)
        g = group_bar(fits, det, s["pub_file"], s["fit_band_um"])
        g["published_bins_fit"] = "sampled" if sampled else "least squares"
        in_band = g.pop("_fits")
        g.update(chain_report(in_band) if sampled else {})
        check_masked_bins(target, s, g["published_bins_not_compared_um"])
        wave, d_pub, e_pub, d_ours, e_ours, resid = g.pop("_plot")
        out["groups"][det] = dict(g, published=s["pub_label"], published_file=os.path.relpath(s["pub_file"], PAPER))
        ax = axes[0, col]
        ax.errorbar(
            wave,
            d_pub * PPM,
            e_pub * PPM,
            fmt="o",
            color=INK,
            ms=MS,
            elinewidth=0.8,
            capsize=0,
            label=f"{s['pub_label']} ({det.upper()})",
        )
        ax.errorbar(
            wave,
            d_ours * PPM,
            e_ours * PPM,
            fmt="s",
            color=RED,
            ms=MS,
            elinewidth=0.8,
            capsize=0,
            label=f"this work, offset {g['offset_ppm']:+.0f} ppm removed",
        )
        ax.set_xlabel(r"wavelength ($\mu$m)")
        ax.set_ylabel("transit depth (ppm)")
        legend(ax)
        ax = axes[1, col]
        ax.plot(wave, resid, "o", color=RED, ms=MS)
        ax.axhline(0, color=INK, lw=0.8)
        ax.set_xlabel(r"wavelength ($\mu$m)")
        ax.set_ylabel(r"difference / combined error ($\sigma$)")
    out["pass_all"] = bool(all(g["pass"] for g in out["groups"].values()))
    (topdir / "compare.json").write_text(json.dumps(out, indent=1))
    fig.savefig(topdir / "compare.png", dpi=300)
    for det, g in out["groups"].items():
        print(
            det,
            {
                k: g[k]
                for k in (
                    "n_bins",
                    "offset_ppm",
                    "median_abs_resid_sigma",
                    "fraction_beyond_2sigma",
                    "median_error_ratio_ours_over_published",
                    "slope_ppm_per_um",
                    "slope_err_scaled_ppm_per_um",
                    "slope_over_scaled_err",
                    "published_bins_fit",
                    "pass",
                )
            },
        )
    print("PASS" if out["pass_all"] else "FAIL")
    if not out["pass_all"]:
        print(
            f"{target}: pass bar failed for {[d for d, g in out['groups'].items() if not g['pass']]}", file=sys.stderr
        )
        sys.exit(FAILED_BAR)


if __name__ == "__main__":
    main()
