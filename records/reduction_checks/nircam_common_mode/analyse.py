"""Common-mode arm of GJ3470b_F322W2 against production: spectrum change, residual correlation, pass bar.

Read-only on the products. usage: analyse.py  (Eureka! Python, -E -s)
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import ascii

FROZEN = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/52c9295/code/reduction_pipeline")
sys.path.insert(0, str(FROZEN))
from compare import fitted_rp, group_bar  # noqa: E402
import reduce as r  # noqa: E402

PROD = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/GJ3470b_F322W2")
ARM = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_tests/cm_arm/GJ3470b_F322W2")
DET, PPM = "nrcalong", 1e6
s = r.load_settings("GJ3470b_F322W2", DET)
NW, NKEPT = s["nwalkers"], s["nsteps"] - s["nburn"]


def depths(f: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    rp = f["rp"].to_numpy()
    return rp**2, 2 * rp * 0.5 * (f["err_lo"].to_numpy() + f["err_hi"].to_numpy())


def residual_matrix(topdir: Path, grid: str) -> np.ndarray:
    files = glob.glob(str(topdir / DET / f"Stage5_{grid}" / "chunk*" / "S5_*" / "*" / "*Table_Save_ch*.txt"))
    by_ch = {}
    for fn in files:
        t = ascii.read(fn)
        for ch in sorted(set(np.round(t["wavelength"], 9))):
            sel = np.round(t["wavelength"], 9) == ch
            by_ch[ch] = np.asarray(t["residuals"][sel], float)
    waves = sorted(by_ch)
    return np.array([by_ch[w] for w in waves])  # channel x time


def corr_stats(m: np.ndarray) -> tuple[float, float]:
    keep = np.all(np.isfinite(m), axis=0)
    c = np.corrcoef(m[:, keep])
    off = c[np.triu_indices_from(c, 1)]
    return float(off.mean()), float(np.mean(np.diag(c, 1)))


def cm1(topdir: Path, grid: str) -> np.ndarray:
    files = sorted(glob.glob(str(topdir / DET / f"Stage5_{grid}" / "chunk*" / "S5_*" / "*" / "S5_emcee_fitparams_ch*.csv")),
                   key=lambda f: int(f.rsplit("_ch", 1)[1].split(".")[0]))
    return np.array([pd.read_csv(f).set_index("Parameter").loc["cm1", "50th"] for f in files])


def main() -> None:
    for grid in ("sci", "pub"):
        p, a = fitted_rp(PROD, DET, grid, NW, NKEPT), fitted_rp(ARM, DET, grid, NW, NKEPT)
        assert np.allclose(p["wave_low"], a["wave_low"]) and len(p) == len(a)
        dp, ep = depths(p)
        da, ea = depths(a)
        d = (da - dp) * PPM
        z = (da - dp) / ep
        k = cm1(ARM, grid)
        print(f"\n== {grid} grid, {len(d)} bins")
        print(f"  depth change arm - production: mean {d.mean():+.1f} ppm, rms about mean {d.std():.1f} ppm, "
              f"rms {np.sqrt(np.mean(d**2)):.1f} ppm, largest {d[np.argmax(abs(d))]:+.1f} ppm")
        print(f"  in production errors (median {np.median(ep) * PPM:.0f} ppm): mean {z.mean():+.3f}, rms about mean "
              f"{z.std():.3f}, largest {z[np.argmax(abs(z))]:+.3f}, bins beyond 0.5: {int(np.sum(abs(z - z.mean()) > 0.5))}")
        x = 0.5 * (a["wave_low"] + a["wave_hig"]).to_numpy()
        slope = np.polyfit(x - x.mean(), d, 1)[0]
        print(f"  slope of the change {slope:+.1f} ppm/um ({slope * (x.max() - x.min()):+.1f} ppm across the band)")
        print(f"  error ratio arm / production: median {np.median(ea / ep):.3f} (range {np.min(ea / ep):.3f}-"
              f"{np.max(ea / ep):.3f}); scatter_mult median {np.median(p['scatter_mult']):.3f} -> "
              f"{np.median(a['scatter_mult']):.3f}")
        print(f"  cm1 median {np.median(k):.3f}, range {k.min():.3f}-{k.max():.3f}; shortest arm chain/tau "
              f"{a['chain_over_tau'].min():.0f}")
        mp, ma = residual_matrix(PROD, grid), residual_matrix(ARM, grid)
        print(f"  residual correlation across channels (mean off-diagonal r, neighbours r): production "
              f"{corr_stats(mp)[0]:.3f}, {corr_stats(mp)[1]:.3f}; arm {corr_stats(ma)[0]:.3f}, {corr_stats(ma)[1]:.3f}")
        print(f"  residual rms per channel (median, ppm): production {np.median(np.nanstd(mp, axis=1)) * PPM:.0f}, "
              f"arm {np.median(np.nanstd(ma, axis=1)) * PPM:.0f}")
        pd.DataFrame({"wave_low": a["wave_low"], "wave_hig": a["wave_hig"], "depth_prod_ppm": dp * PPM,
                      "err_prod_ppm": ep * PPM, "depth_arm_ppm": da * PPM, "err_arm_ppm": ea * PPM,
                      "change_ppm": d, "change_over_err": z, "cm1": k}).to_csv(ARM.parent / f"change_{grid}.csv")
    for name, top in (("production", PROD), ("arm", ARM)):
        g = group_bar(top, DET, s["pub_file"], NW, NKEPT, s["fit_band_um"])
        g.pop("_plot")
        print(f"\npass bar {name}: " + ", ".join(f"{k} {g[k]:.3f}" for k in (
            "offset_ppm", "median_abs_resid_sigma", "fraction_beyond_2sigma", "median_error_ratio_ours_over_published",
            "slope_ppm_per_um", "slope_err_scaled_ppm_per_um", "slope_over_scaled_err")) + f"; checks {g['checks']}; "
              f"pass {g['pass']}")


if __name__ == "__main__":
    main()
