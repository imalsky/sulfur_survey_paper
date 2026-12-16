"""Recovered minus injected depth and pulls for the injection-recovery test.

usage: analyze_inject.py TESTDIR OUT_JSON
Per detector and realisation: delta = recovered depth - injected depth (ppm), pull = delta / fitted depth error,
both as fitted and after removing the weighted-mean offset of delta (weights 1/err^2; the offset is also removed in the
comparison with the published spectrum). Also the linear trend of delta with wavelength (ppm per um), the amplitude
of the injected sinusoid found in delta (should be 0), and the median fitted scatter_mult.
Depth = rp^2 (50th percentile of rp), error = 2 rp (84th - 16th)/2, as in collect.py.
"""

import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from collect import read_channels  # noqa: E402

PPM = 1e6
SINE_PERIOD_UM = 0.4


def stats(delta_ppm: np.ndarray, err_ppm: np.ndarray, wave: np.ndarray) -> dict:
    """Return the pull, offset, trend and injected-sinusoid statistics of one realisation."""
    w = 1 / err_ppm**2
    off = np.sum(w * delta_ppm) / np.sum(w)
    pull, pull0 = delta_ppm / err_ppm, (delta_ppm - off) / err_ppm
    slope = np.polyfit(wave, delta_ppm, 1)[0]
    basis = np.column_stack(
        [np.sin(2 * np.pi * wave / SINE_PERIOD_UM), np.cos(2 * np.pi * wave / SINE_PERIOD_UM), np.ones_like(wave)]
    )
    coef = np.linalg.lstsq(basis * np.sqrt(w)[:, None], delta_ppm * np.sqrt(w), rcond=None)[0]
    return {
        "mean_delta_ppm": float(np.mean(delta_ppm)),
        "weighted_mean_delta_ppm": float(off),
        "rms_delta_ppm": float(np.sqrt(np.mean(delta_ppm**2))),
        "pull_mean": float(pull.mean()),
        "pull_rms": float(np.sqrt(np.mean(pull**2))),
        "pull_std": float(pull.std(ddof=1)),
        "pull_mean_offset_removed": float(pull0.mean()),
        "pull_rms_offset_removed": float(np.sqrt(np.mean(pull0**2))),
        "trend_ppm_per_um": float(slope),
        "sine_amp_in_delta_ppm": float(np.hypot(coef[0], coef[1])),
        "median_depth_err_ppm": float(np.median(err_ppm)),
    }


def main() -> None:
    """Analyse every realisation of the test folder given on the command line and write the JSON summary."""
    testdir, out_json = Path(sys.argv[1]), sys.argv[2]
    out = {}
    for det in ("nrs1", "nrs2"):
        reals, all_pull, all_pull0 = {}, [], []
        for truth_file in sorted(glob.glob(str(testdir / f"syn_{det}_r*" / "inject_truth.json"))):
            rname = Path(truth_file).parent.name.split("_")[-1]
            truth = json.loads(Path(truth_file).read_text())
            wave, inj = np.array(truth["wave_um"]), np.array(truth["depth_injected"])
            ch = read_channels(sorted(glob.glob(str(testdir / rname / det / "chunk*" / "S5_*" / "ap4_bg*"))), len(wave))
            if np.isnan(ch["rp"]).any():
                reals[rname] = {"error": f"{int(np.isnan(ch['rp']).sum())} channels missing"}
                continue
            depth, err = ch["rp"] ** 2, 2 * ch["rp"] * ch["rp_err"]
            delta, err_ppm = (depth - inj) * PPM, err * PPM
            s = stats(delta, err_ppm, wave)
            s.update(
                shift=truth["shift"],
                scatter_mult_median=float(np.nanmedian(ch["scatter_mult"])),
                delta_ppm=delta.tolist(),
                pull=(delta / err_ppm).tolist(),
            )
            reals[rname] = s
            all_pull.append(delta / err_ppm)
            w = 1 / err_ppm**2
            all_pull0.append((delta - np.sum(w * delta) / np.sum(w)) / err_ppm)
        out[det] = {"realisations": reals}
        if all_pull:
            p, p0 = np.concatenate(all_pull), np.concatenate(all_pull0)
            out[det]["all"] = {
                "n_pulls": int(p.size),
                "pull_mean": float(p.mean()),
                "pull_rms": float(np.sqrt(np.mean(p**2))),
                "pull_mean_offset_removed": float(p0.mean()),
                "pull_rms_offset_removed": float(np.sqrt(np.mean(p0**2))),
            }
    Path(out_json).write_text(json.dumps(out, indent=1))
    for det in out:
        print(det, out[det].get("all"))
        for r, s in out[det]["realisations"].items():
            print(
                "  ",
                r,
                {
                    k: (round(v, 3) if isinstance(v, float) else v)
                    for k, v in s.items()
                    if k not in ("delta_ppm", "pull")
                },
            )


if __name__ == "__main__":
    main()
