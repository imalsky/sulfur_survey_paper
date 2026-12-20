"""emcee fit of one Stage 1-3 variant's Stage 4 `pub` light curves with the trace's production model, unchanged.

The model, priors, walkers, steps and seeds are those of ../mcmc.py variant 'control' (which reproduces production
Stage 5 to 3.3 ppm rms): orbit fixed to production's white-light fit (w107lib.OURS), limb darkening fixed to the
variant's own Stage 4 ExoTiC-LD values, manual_clip [[0, 250]], ramp, linear baseline, fitted error multiplier. Only
the light curves change.

MODEL (optional, default 'control') names another fit variant of the trace's mcmc.py (dyrek_all: Dyrek's c2 term,
free limb darkening and white-light orbit), to combine a Stage 1-3 change with his fit choices.

usage: python mcmc13.py NPROC NAME LCDATA_H5 [MODEL]   (writes mcmc_<NAME>.csv beside this script, then done_<NAME>)
"""

import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import mcmc  # noqa: E402  (the trace's model; its import loads the production light curves, replaced below)


def load(path: str) -> dict:
    s4 = xr.open_dataset(path)
    return {
        "time": s4.time.values,
        "flux": s4.data.values,
        "err": s4.err.values,
        "mask": s4.mask.values,
        "ld": s4["exotic-ld_quad"].values,
        "ypos": s4.centroid_y.values,
        "ywidth": s4.centroid_sy.values,
        "wave_low": s4.wave_low.values,
        "wave_hi": s4.wave_hi.values,
    }


def main() -> None:
    nproc, name, path = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    model = sys.argv[4] if len(sys.argv) > 4 else "control"
    assert model in mcmc.VARIANTS, model
    data = load(path)
    prod = mcmc.DATA
    assert data["flux"].shape == prod["flux"].shape, (data["flux"].shape, prod["flux"].shape)
    assert np.allclose(data["time"], prod["time"], rtol=0, atol=1e-9)
    assert np.allclose(data["wave_low"], prod["wave_low"]) and np.allclose(data["wave_hi"], prod["wave_hi"])
    mcmc.DATA = data  # forked workers inherit it
    with Pool(nproc) as pool:
        rows = pool.map(mcmc.one, [(ch, model) for ch in range(data["flux"].shape[0])], chunksize=1)
    out = pd.DataFrame(rows)
    out["variant"], out["model"] = name, model
    out.to_csv(HERE / f"mcmc_{name}.csv", index=False, float_format="%.8g")
    (HERE / f"done_{name}").write_text("done\n")
    print(name, "done", flush=True)


if __name__ == "__main__":
    main()
