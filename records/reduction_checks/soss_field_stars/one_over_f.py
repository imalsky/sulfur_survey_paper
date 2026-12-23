"""Simulate what a constant field star does to the depth through exoTEDRF's 1/f step, for WASP-39b and WASP-96b.

usage: one_over_f.py prepare WORK           (Eureka! Python -E -s): the star's image and the pixel noise of both visits
       one_over_f.py simulate WORK VISIT    (exoTEDRF Python -s): writes one_over_f_VISIT.csv beside this script

A made series of 60 integrations (the visit's deep frame less the star, a box transit, white pixel noise) goes through
both 1/f steps and the box extraction. Columns, ppm of depth against the same series without the star, mean over
SEEDS and the detector columns of each R = 100 bin: star_left_in (the spectra made before the subtraction),
subtracted_last (after both 1/f steps), subtracted_between (before the second, as the driver does).
"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]
CRDS = Path("/scratch/imalsky/crds_cache/references/jwst/niriss")
VISITS = ("WASP-39b", "WASP-96b")
SEEDS = (1, 2)
N_INT, FIRST, LAST = 60, 15, 45
BANDS = {1: (0.85, 2.81), 2: (0.63, 0.85)}  # um, the survey's fit bands


def prepare(work):
    """Save per visit the star's image from the driver's fit, the deep frame, its trace and the pixel noise."""
    import tomllib

    from astropy.io import fits

    sys.path.insert(0, str(PAPER / "code" / "reduction_pipeline"))
    import soss_field_stars as stars

    targets = tomllib.loads((PAPER / "code/reduction_pipeline/targets.toml").read_text())
    for visit in VISITS:
        t, folder = targets[f"{visit}_SOSS"], PAPER / "data/inhouse_reductions" / f"{visit}_SOSS"
        stage2 = folder / "exotedrf/firstpass/pipeline_outputs_directory/Stage2"
        frame = fits.getdata(next(stage2.glob("*deepframe.fits")), "Interpolated").astype(float)
        rows = stars.read_centroids(next(stage2.glob("*centroids.csv")))
        trace = CRDS / "jwst_niriss_spectrace_0023.fits"
        image, record = stars.model_field_stars(frame, rows, trace, t["field_stars"], t["teff"])
        with fits.open(sorted((folder / "uncal").glob("*seg001*"))[0], memmap=False) as h:
            raw, head = h["SCI"], h[0].header
            seconds = head["TGROUP"] * (head["NGROUPS"] - 1)
            n = min(40, raw.shape[0])
            slope = np.stack([raw.section[i, -1].astype("f4") - raw.section[i, 0].astype("f4") for i in range(n)])
        change = np.diff(slope / seconds, axis=0)[::2]
        near = (abs(np.arange(256)[:, None] - rows[:, None, :]) < 20).any(0)
        for k in (0, 1):  # odd and even rows have their own level
            change[:, k::2] -= np.nanmedian(np.where(near, np.nan, change)[:, k::2], axis=1)[:, None]
        noise = 1.4826 * np.median(abs(change), axis=0) / 2**0.5
        np.savez(work / f"{visit}.npz", image=image, noise=noise, frame=frame, rows=rows, depth=t["rp_rs"] ** 2)
        print(visit, record)


def simulate(work, visit):
    """Write the change of depth per bin for the three orders of the steps."""
    import pandas as pd
    from astropy.io import fits
    from exotedrf import stage1, stage3
    from jwst import datamodels

    z = np.load(work / f"{visit}.npz")
    rows, depth, image = z["rows"], float(z["depth"]), z["image"].astype("f4")
    noise = np.clip(np.nan_to_num(z["noise"]), 0.01, None).astype("f4")
    target = z["frame"].astype("f4") - image
    light = np.ones(N_INT, "f4")
    light[FIRST:LAST] -= depth
    centroids = pd.DataFrame({"xpos": np.arange(2048)} | {f"ypos o{k + 1}": rows[k] for k in range(3)})

    def step(cube):
        model = datamodels.CubeModel(cube.astype("f4"))
        model.meta.subarray.name = "SUBSTRIP256"
        done = stage1.oneoverfstep_scale([model], baseline_ints=[FIRST, LAST - N_INT], save_results=False,
                                         timeseries=light, centroids=centroids, method="achromatic")  # fmt: skip
        return np.asarray(done[0].data)

    def depths(cube, order):
        y = rows[order - 1]
        good = np.isfinite(y)
        end = None if order == 1 else int(good.sum())
        rows_in = y if order == 1 else y[good]
        flux = stage3.do_box_extraction(cube, np.ones_like(cube), rows_in, 35, extract_end=end, progress=False)[0]
        flux[flux == 0] = np.nan
        return 1 - flux[FIRST:LAST].mean(0) / np.r_[flux[:FIRST], flux[LAST:]].mean(0)

    cases = {f"{name}_ppm": {1: [], 2: []} for name in ("star_left_in", "subtracted_last", "subtracted_between")}
    for seed in SEEDS:
        random = np.random.default_rng(seed).standard_normal((N_INT, 256, 2048), dtype="f4") * noise
        alone = target * light[:, None, None] + random
        once = step(alone + image)
        twice = step(once)
        cubes = (twice, twice - image, step(once - image))
        reference = step(step(alone))
        for order in BANDS:
            without = depths(reference, order)
            for name, cube in zip(cases, cubes, strict=True):
                cases[name][order].append((depths(cube, order) - without) * 1e6)
    table = []
    for order, (low, high) in BANDS.items():
        wave = np.mean(fits.getdata(CRDS / "jwst_niriss_wavemap_0022.fits", order)[20:-20, 20:-20], axis=0)
        edges = np.exp(np.arange(np.log(low), np.log(high), 0.01))
        for a, b in zip(edges, edges[1:], strict=False):
            here = (wave >= a) & (wave < b)
            here[:10] = here[-10:] = False
            if here.any():
                values = {name: round(float(np.nanmean(np.array(c[order])[:, here])), 1) for name, c in cases.items()}
                table.append({"order": order, "wl_lo": round(a, 5), "wl_hi": round(b, 5)} | values)
    table = pd.DataFrame(table)
    table.to_csv(HERE / f"one_over_f_{visit}.csv", index=False)
    print(visit, table.groupby("order").agg(["min", "max", "mean"]).round(1).T.to_string())


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare(Path(sys.argv[2]))
    else:
        simulate(Path(sys.argv[2]), sys.argv[3])
