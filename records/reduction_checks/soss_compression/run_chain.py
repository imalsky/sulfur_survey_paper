"""Run the production exoTEDRF Stage 1-2 steps on one segment, one step group at a time, and box-sum after each.

usage: run_chain.py UNCAL TS_NPY VARIANT OUT_DIR

VARIANT: prod (the production steps), skip (both OneOverFStep groups skipped: no group-level background or 1/f),
or an oof_method name (scale-achromatic-window, solve) used at both levels. Settings are the production template
(code/reduction_pipeline/templates/SOSS/run_DMS.yaml) through soss_stage123.stage_kwargs; the inputs that differ
from production: one segment, baseline_ints [55] (its integrations before the transit), the production first-pass
pixel flags and centroids, TS_NPY as soss_timeseries, plots off, TracingStep not run (it changes no data).
After each group, OUT_DIR/<n>_<group>.npz holds per order the 35-row box sum (exoTEDRF's do_box_extraction rule at
the production centroids) per integration: for ramps the least-squares slope over groups, for rates the rate.
"""

import string
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

P = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
sys.path.insert(0, str(P / "code" / "reduction_pipeline"))
import soss_stage123 as S  # noqa: E402

PROD = P / "data/inhouse_reductions/WASP-39b_SOSS/exotedrf/firstpass/pipeline_outputs_directory"
CENTROIDS = PROD / "Stage2/jw01366001001_04101_00001_nis_centroids.csv"
FLAGS = PROD / "Stage1/jw01366001001_04101_00001-seg002_nis_pixelflags.fits"
BACKGROUND = P / "records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy"
BASELINE = [55]
WIDTH = 35


def box_weights(y: np.ndarray, dimy: int) -> np.ndarray:
    """Weights [dimy, nx] that reproduce exoTEDRF stage3.do_box_extraction (zero where it returns zero)."""
    w = np.zeros((dimy, y.size))
    for x, yc in enumerate(y):
        if not np.isfinite(yc):
            continue
        up, low = min(yc + WIDTH / 2, dimy), max(yc - WIDTH / 2, 0)
        if up >= dimy - 1 or low == 0:
            continue  # do_box_extraction leaves these columns at zero
        uw, lw = int(np.floor(up)), int(np.ceil(low))
        w[lw:uw, x] = 1.0
        w[uw, x] += up % 1
        w[lw, x] += 1 - low % 1
    return w


def measure(results, weights, out: Path, tag: str) -> None:
    res = {}
    for name, w in weights.items():
        parts = []
        for r in results:
            for i in range(r.data.shape[0]):
                d = np.nan_to_num(np.asarray(r.data[i], dtype=np.float64))
                parts.append(np.einsum("...yx,yx->...x", d, w))
        a = np.array(parts)
        if a.ndim == 3:  # ramps: [nint, ngroup, nx]
            g = np.arange(a.shape[1]) - (a.shape[1] - 1) / 2
            res[name] = np.einsum("igx,g->ix", a, g) / np.sum(g**2)
            res[name + "_last_minus_first"] = a[:, -1] - a[:, 0]
        else:
            res[name] = a
    np.savez(out / f"{tag}.npz", **res)


def main() -> None:
    uncal, ts_file, variant, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
    out.mkdir(parents=True, exist_ok=True)
    values = {
        "crds_cache_path": "'/scratch/imalsky/crds_cache'",
        "input_dir": f"'{Path(uncal).parent}/'",
        "soss_background_file": f"'{BACKGROUND}'",
        "soss_timeseries": "None",
        "centroids": f"'{CENTROIDS}'",
        "outlier_maps": "None",
        "baseline_ints": str(BASELINE),
        "st_teff": "5485",
        "st_logg": "4.453",
        "st_met": "0.01",
        "planet_letter": "'b'",
    }
    yaml = out / "run.yaml"
    yaml.write_text(string.Template(S.TEMPLATE.read_text()).substitute(values))
    from exotedrf.utils import parse_config

    c = parse_config(str(yaml))
    if variant not in ("prod", "skip"):
        c["oof_method"] = variant
    c = {**c, "do_plots": False}
    ts = np.load(ts_file)
    cen = pd.read_csv(CENTROIDS, comment="#")
    weights = {
        "order1": box_weights(cen["ypos o1"].to_numpy(), 256),
        "order2": box_weights(cen["ypos o2"].to_numpy(), 256),
    }
    S.no_multiprocessing_locks()
    import os

    os.chdir(out)
    k1 = {**S.stage_kwargs(1, c), "soss_timeseries": ts, "pixel_masks": [str(FLAGS)]}
    k2 = {**S.stage_kwargs(2, c), "soss_timeseries": ts, "pixel_masks": [str(FLAGS)]}
    results = S.open_ramps([uncal])
    measure(results, weights, out, "00_uncal")
    n = 1
    plan = [(1, g) for g in S.GROUPS["1a"]] + [(1, ["RampFitStep"]), (1, ["GainScaleStep"])]
    plan += [(2, g) for g in S.GROUPS["2"][:-1]] + [(2, ["BadPixStep"])]
    for stage, group in plan:
        kw = k1 if stage == 1 else k2
        if variant == "skip" and group == ["OneOverFStep"]:
            continue
        every = S.STAGE1_STEPS if stage == 1 else S.STAGE2_STEPS
        if set(group) <= set(kw["skip_steps"]):
            continue
        t0 = time.time()
        fn = S.stage_function(stage)
        results = fn(results, **{**kw, "skip_steps": [s for s in every if s not in group or s in kw["skip_steps"]]})
        if isinstance(results, tuple):
            results = results[0]
        tag = f"{n:02d}_s{stage}_{'+'.join(group)}"
        measure(results, weights, out, tag)
        print(f"STEP {tag} {time.time() - t0:.0f} s", flush=True)
        n += 1
    (out / "DONE").write_text("done\n")


if __name__ == "__main__":
    main()
