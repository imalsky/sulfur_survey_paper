"""Test of exoTEDRF's 1/f step alone with a chromatic transit that dims the whole PSF, wings included.

usage: synth_1f.py UNCAL F_DIR TS_ORIG TS_INJ METHOD OUT_DIR

The segment goes through the production steps before the group-level 1/f step (DQ init, saturation, superbias,
reference pixels, then the group-level background subtraction that run_stage1 runs before OneOverFStep). A copy is
made in which every pixel is multiplied by 1 + AMP (f - 1), with f the flux ratio of the injected depth change
(prep.py) of the order whose trace centre is nearest. Both cubes then get the 1/f step METHOD at group level
(stage1.oneoverfstep_scale or oneoverfstep_solve, background None: the background stays subtracted), a least-squares
slope over groups, and the same METHOD at integration level. Box sums (35 rows, production centroids) are saved
after the group level and after both levels: OUT_DIR/<METHOD>.npz. METHOD: scale-achromatic, scale-achromatic-window,
scale-chromatic (with the exact per-column light curves), solve, or none.
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/soss_compress")
from run_chain import BACKGROUND, BASELINE, CENTROIDS, FLAGS, S, box_weights  # noqa: E402

# Scale of the injected depth change: 10 times the structured table's by default, for precision (the step is linear
# in it); SYNTH_AMP=1 for the real-spectrum table.
AMP = float(__import__("os").environ.get("SYNTH_AMP", "10"))


def flux_map(fdir: Path, cen: pd.DataFrame, nint: int, ny: int, nx: int) -> np.ndarray:
    """Per-pixel factor [nint, ny, nx]: 1 + AMP (f - 1) of the nearest order's column; 1 off the injected columns."""
    fac = {k: np.ones((nint, nx)) for k in (1, 2, 3)}
    for k in (1, 2):
        z = np.load(fdir / f"f_order{k}.npz")
        fac[k][:, z["columns"]] = 1 + AMP * (z["f"] - 1)
    y = np.stack([cen[f"ypos o{k}"].to_numpy() for k in (1, 2, 3)])  # [3, nx]
    dist = np.abs(np.arange(ny)[None, :, None] - np.where(np.isfinite(y), y, 1e9)[:, None, :])  # [3, ny, nx]
    near = np.argmin(dist, axis=0) + 1
    out = np.ones((nint, ny, nx), dtype=np.float32)
    for k in (1, 2):
        sel = near == k
        out[:, sel] = np.broadcast_to(fac[k][:, None, :], (nint, ny, nx))[:, sel]
    return out


def correct(models, method, ts, ts2d, level_masks, cen_dict):
    """Run one 1/f method on a list of models; return the corrected list."""
    from exotedrf import stage1

    if method == "none":
        return models
    if method == "solve":
        return stage1.oneoverfstep_solve(
            models,
            baseline_ints=BASELINE,
            trace_width=70,
            background=None,
            save_results=False,
            pixel_masks=level_masks,
            centroids=cen_dict,
        )
    kind = method.split("scale-")[-1]
    if kind == "chromatic":
        return stage1.oneoverfstep_scale(
            models,
            baseline_ints=BASELINE,
            inner_mask_width=40,
            outer_mask_width=70,
            background=None,
            timeseries=ts2d[0],
            timeseries_o2=ts2d[1],
            save_results=False,
            pixel_masks=level_masks,
            method=kind,
            centroids=cen_dict,
        )
    return stage1.oneoverfstep_scale(
        models,
        baseline_ints=BASELINE,
        inner_mask_width=40,
        outer_mask_width=70,
        background=None,
        timeseries=ts,
        save_results=False,
        pixel_masks=level_masks,
        method=kind,
        centroids=cen_dict,
    )


def slopes(model):
    """Least-squares slope over groups of a ramp model: a rate CubeModel (DN per group step)."""
    from jwst import datamodels

    d = np.asarray(model.data, dtype=np.float64)
    g = np.arange(d.shape[1]) - (d.shape[1] - 1) / 2
    rate = np.einsum("igyx,g->iyx", d, g) / np.sum(g**2)
    cube = datamodels.CubeModel(data=rate.astype(np.float32))
    cube.err = np.ones_like(cube.data)
    cube.dq = np.zeros(cube.data.shape, dtype=np.uint32)
    cube.update(model)
    cube.meta.subarray.name = model.meta.subarray.name
    return cube


def boxes(model, weights):
    d = np.nan_to_num(np.asarray(model.data, dtype=np.float64))
    return {k: np.einsum("iyx,yx->ix", d, w) for k, w in weights.items()}


def main() -> None:
    from astropy.io import fits

    uncal, fdir, ts_o, ts_i, method, out = (
        sys.argv[1],
        Path(sys.argv[2]),
        sys.argv[3],
        sys.argv[4],
        sys.argv[5],
        Path(sys.argv[6]),
    )
    out.mkdir(parents=True, exist_ok=True)
    import os

    os.chdir(out)
    S.no_multiprocessing_locks()
    t0 = time.time()
    from exotedrf import stage2
    from exotedrf.stage1 import run_stage1

    def before_1f(path):
        models = S.open_ramps([path])
        skip = [s for s in S.STAGE1_STEPS if s not in ("DQInitStep", "SaturationStep", "SuperBiasStep", "RefPixStep")]
        models = run_stage1(
            models,
            mode="NIRISS/SOSS",
            save_results=False,
            skip_steps=skip,
            do_plot=False,
            flag_up_ramp=False,
            rejection_threshold=15,
            flag_in_time=True,
            time_rejection_threshold=10,
        )
        return stage2.BackgroundStep(
            models, baseline_ints=BASELINE, background_model=str(BACKGROUND), output_dir="./"
        ).run(save_results=False, do_plot=False)[0]

    models = before_1f(uncal)
    print(f"steps before 1/f: {time.time() - t0:.0f} s", flush=True)
    m0 = models[0]
    nint, ng, ny, nx = m0.data.shape
    cen = pd.read_csv(CENTROIDS, comment="#")
    cen_dict = {
        "xpos": cen["xpos"].to_numpy(),
        "ypos o1": cen["ypos o1"].to_numpy(),
        "ypos o2": cen["ypos o2"].to_numpy(),
        "ypos o3": cen["ypos o3"].to_numpy(),
    }
    fac = flux_map(fdir, cen, nint, ny, nx)
    ts = {"orig": np.load(ts_o), "syn": np.load(ts_o) * (1 + AMP * (np.load(ts_i) / np.load(ts_o) - 1))}
    inj = os.environ.get("SYNTH_INJ")  # the raw-injected copy in place of the scaled cube (AMP must be 1)
    if inj:
        m1 = before_1f(inj)[0]
        if os.environ.get("SYNTH_TS") == "same":
            ts["syn"] = ts["orig"]
    else:
        m1 = m0.copy()
        m1.data = (m0.data * fac[:, None]).astype(np.float32)
    # exact per-column light curves for scale-chromatic: the white curve of the copy times its injected factor
    ts2d = {}
    for name in ("orig", "syn"):
        per = []
        for k in (1, 2):
            f = np.ones((nint, nx))
            if name == "syn":
                z = np.load(fdir / f"f_order{k}.npz")
                f[:, z["columns"]] = 1 + AMP * (z["f"] - 1)
            per.append(np.load(ts_o)[:, None] * f)
        ts2d[name] = per
    flags = [fits.getdata(FLAGS)]
    weights = {
        "order1": box_weights(cen["ypos o1"].to_numpy(), ny),
        "order2": box_weights(cen["ypos o2"].to_numpy(), ny),
    }
    res = {}
    for name, m in (("orig", m0), ("syn", m1)):
        t1 = time.time()
        g = correct([m], method, ts[name], ts2d[name], flags, cen_dict)[0]
        r = slopes(g)
        for k, v in boxes(r, weights).items():
            res[f"{name}_group_{k}"] = v
        r2 = correct([r], method, ts[name], ts2d[name], flags, cen_dict)[0]
        for k, v in boxes(r2, weights).items():
            res[f"{name}_both_{k}"] = v
        print(f"{method} {name}: {time.time() - t1:.0f} s", flush=True)
    res["amp"] = AMP
    np.savez(out / f"{method}.npz", **res)
    (out / f"{method}.DONE").write_text("done\n")


if __name__ == "__main__":
    main()
