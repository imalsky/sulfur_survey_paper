"""Compare one pilot spectrum with its published spectrum, bin for bin, and check the white-light health.

usage: compare.py VISIT GRID ORDER [VARIANT]
Pass bar (methods.md "Accepting a spectrum", survey compare.py): after one weighted constant offset,
  z = (ours - offset - published) / sqrt(our err^2 + published err^2);
  pass = median |z| < 0.5, fraction |z| > 2 below 5 %, median(our err / published err) in [0.7, 1.4].
Depths are (Rp/R*)^2; our error is 2 Rp/R* x the mean of the 16th/84th distances (as the survey compare.py).
Writes results/<visit>_<grid>_o<order>.json and spectra/<visit>_<grid>_o<order>.csv.
"""

import glob
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = Path("/scratch/imalsky/soss_pilot")
PPM = 1e6
NWALKERS = 50
# Wavelength windows (um) where published reductions report extra structure; each is reported separately.
WINDOWS = {
    "below_0.85": (0.0, 0.85),
    "0.85-1.0_order_overlap_edge": (0.85, 1.0),
    "1.0-1.7": (1.0, 1.7),
    "1.7-2.8_1f_sensitive": (1.7, 2.9),
    "1.95-2.10_w96_zeroth_order": (1.95, 2.10),
    "2.40-2.60_field_star": (2.40, 2.60),
}
BIN_MINUTES = (2, 5, 10, 15, 20, 30)


def chain_over_tau(samples_file: str, nkept: int) -> float:
    """Return the kept chain length divided by the longest integrated autocorrelation time over the parameters."""
    import emcee
    import h5py

    with h5py.File(samples_file, "r") as f:
        flat = np.stack([np.asarray(f[k][:], dtype=np.float64) for k in f if k != "sample"], axis=1)
    chain = flat.reshape(nkept, NWALKERS, flat.shape[1])
    return chain.shape[0] / float(np.max(emcee.autocorr.integrated_time(chain, tol=0)))


def ours(visit: str, tag: str, nkept: int | None) -> pd.DataFrame:
    """Read our fitted depth and its lower and upper errors per channel, sorted by channel."""
    files = glob.glob(str(DATA / visit / f"Stage5_{tag}" / "chunk*" / "S5_*" / "*" / "S5_emcee_fitparams_ch*.csv"))
    rows = []
    for f in files:
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        r = {
            "ch": ch,
            "rp": t.loc["rp", "50th"],
            "lo": t.loc["rp", "50th"] - t.loc["rp", "16th"],
            "hi": t.loc["rp", "84th"] - t.loc["rp", "50th"],
            "scatter_mult": t.loc["scatter_mult", "50th"],
        }
        if nkept:
            r["chain_over_tau"] = chain_over_tau(f.replace("fitparams", "samples").replace(".csv", ".h5"), nkept)
        rows.append(r)
    return pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)


def white_health(visit: str, order: int) -> dict:
    """Summarise the white-light fit: residual rms against the Stage 4 expectation, and binned correlated noise."""
    from astropy.table import Table

    found = glob.glob(str(DATA / visit / f"Stage5_white_o{order}" / "S5_*" / "*" / "S5_*_Table_Save_white.txt"))
    tab = Table.read(found[0], format="ascii.ecsv")
    t = np.asarray(tab["time"], dtype=np.float64)
    resid = np.ma.filled(np.ma.asarray(tab["lcdata"] - tab["model"], dtype=np.float64), np.nan)
    err = np.ma.filled(np.ma.asarray(tab["lcerr"], dtype=np.float64), np.nan)
    ok = np.isfinite(resid) & np.isfinite(err)
    t, resid, err = t[ok], resid[ok], err[ok]
    rms = float(np.std(resid))
    dt_min = float(np.median(np.diff(t)) * 24 * 60)
    beta = {}
    for m in BIN_MINUTES:
        n = max(int(round(m / dt_min)), 1)
        nb = resid.size // n
        if nb < 5:
            continue
        b = resid[: nb * n].reshape(nb, n).mean(axis=1)
        expect = rms / np.sqrt(n) * np.sqrt(nb / (nb - 1.0))
        beta[f"{m}_min"] = float(np.std(b) / expect)
    # Table_Save lcerr already carries the fitted scatter_mult, so the expected noise is taken from Stage 4 err_white.
    import h5py

    s4 = glob.glob(
        str(
            DATA / visit / f"Stage4_{json.loads((DATA / visit / f'orbit_o{order}.json').read_text())['grid']}"
            f"_o{order}" / "S4_*" / "*" / "S4_*_LCData.h5"
        )
    )
    with h5py.File(sorted(s4)[-1], "r") as f:
        e4, f4 = np.asarray(f["err_white"][:], dtype=np.float64), np.asarray(f["flux_white"][:], dtype=np.float64)
    expected = float(np.nanmedian(e4 / np.nanmedian(f4)))
    return {
        "n_points": int(resid.size),
        "cadence_min": dt_min,
        "rms_ppm": rms * PPM,
        "stage4_expected_ppm": expected * PPM,
        "rms_over_stage4_expected": rms / expected,
        "median_lcerr_ppm_includes_scatter_mult": float(np.median(err)) * PPM,
        "binned_rms_over_white_expectation": beta,
        "table": found[0],
    }


def main() -> None:
    """Compare our spectrum with the published one, then write the result json, the spectrum csv and a summary."""
    visit, grid, order = sys.argv[1], sys.argv[2], int(sys.argv[3])
    variant = sys.argv[4] if len(sys.argv) > 4 else ""
    nkept = int(sys.argv[5]) if len(sys.argv) > 5 else 2000
    tag = f"{grid}_o{order}{variant}"
    pub = pd.read_csv(HERE / "published" / f"{visit}_{grid}_o{order}.csv")
    o = ours(visit, tag, nkept)
    if len(o) != len(pub) or not np.array_equal(o["ch"].to_numpy(), np.arange(len(pub))):
        raise ValueError(f"{tag}: fitted channels {len(o)} do not match {len(pub)} published bins")
    rp = o["rp"].to_numpy()
    d_o, e_o = rp**2 * PPM, 2 * rp * 0.5 * (o["lo"] + o["hi"]).to_numpy() * PPM
    d_p, e_p = pub["depth_ppm"].to_numpy(), pub["err_ppm"].to_numpy()
    good = np.isfinite(d_o) & np.isfinite(e_o) & (e_o > 0)
    sig = np.hypot(e_o, e_p)
    w = 1 / sig**2
    off = float(np.sum((w * (d_o - d_p))[good]) / np.sum(w[good]))
    diff = d_o - off - d_p
    z = diff / sig
    wave = 0.5 * (pub.wave_low + pub.wave_hig).to_numpy()
    coef, cov = np.polyfit(wave[good] - wave[good].mean(), diff[good], 1, w=1 / sig[good], cov="unscaled")
    med, frac2, ratio = (
        float(np.median(np.abs(z[good]))),
        float(np.mean(np.abs(z[good]) > 2)),
        float(np.median(e_o[good] / e_p[good])),
    )
    windows = {}
    for name, (a, b) in WINDOWS.items():
        s = good & (wave >= a) & (wave < b)
        if s.sum():
            windows[name] = {
                "n": int(s.sum()),
                "median_z": float(np.median(z[s])),
                "median_abs_z": float(np.median(np.abs(z[s]))),
                "weighted_mean_diff_ppm": float(np.sum(diff[s] / sig[s] ** 2) / np.sum(1 / sig[s] ** 2)),
                "weighted_mean_diff_err_ppm": float(1 / np.sqrt(np.sum(1 / sig[s] ** 2))),
                "frac_beyond_2": float(np.mean(np.abs(z[s]) > 2)),
            }
    res = {
        "visit": visit,
        "grid": grid,
        "order": order,
        "variant": variant,
        "n_bins": int(good.sum()),
        "n_bins_not_finite": int(np.sum(np.logical_not(good))),
        "offset_ppm": off,
        "median_abs_z": med,
        "fraction_beyond_2sigma": frac2,
        "median_error_ratio_ours_over_published": ratio,
        "checks": {
            "median_abs_z_below_0.5": med < 0.5,
            "fraction_beyond_2_below_0.05": frac2 < 0.05,
            "error_ratio_in_0.7_1.4": 0.7 <= ratio <= 1.4,
        },
        "slope_ppm_per_um": float(coef[0]),
        "slope_err_ppm_per_um": float(np.sqrt(cov[0, 0])),
        "median_scatter_mult": float(np.median(o["scatter_mult"])),
        "windows": windows,
        "bins_beyond_2sigma_um": [
            [float(a), float(b), float(zz)]
            for a, b, zz in zip(pub.wave_low[np.abs(z) > 2], pub.wave_hig[np.abs(z) > 2], z[np.abs(z) > 2])
        ],
    }
    if "chain_over_tau" in o:
        res["shortest_chain_over_tau"] = float(o["chain_over_tau"].min())
    res["pass"] = bool(all(res["checks"].values()))
    res["white_health"] = white_health(visit, order)
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "spectra").mkdir(exist_ok=True)
    (HERE / "results" / f"{visit}_{tag}.json").write_text(json.dumps(res, indent=1))
    pd.DataFrame(
        {
            "wave_low": pub.wave_low,
            "wave_hig": pub.wave_hig,
            "depth_ppm_ours": d_o,
            "err_ppm_ours": e_o,
            "depth_ppm_ours_minus_offset": d_o - off,
            "depth_ppm_published": d_p,
            "err_ppm_published": e_p,
            "z": z,
            "scatter_mult": o["scatter_mult"],
        }
    ).to_csv(HERE / "spectra" / f"{visit}_{tag}.csv", index=False)
    print(
        json.dumps(
            {
                k: res[k]
                for k in (
                    "n_bins",
                    "offset_ppm",
                    "median_abs_z",
                    "fraction_beyond_2sigma",
                    "median_error_ratio_ours_over_published",
                    "slope_ppm_per_um",
                    "median_scatter_mult",
                    "pass",
                )
            }
        )
    )
    print(json.dumps(res["windows"]))
    print(json.dumps({k: v for k, v in res["white_health"].items() if k != "table"}))


if __name__ == "__main__":
    main()
