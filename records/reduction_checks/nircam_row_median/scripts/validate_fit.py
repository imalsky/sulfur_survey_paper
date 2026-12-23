"""Check that fitlabel's least-squares fit of the production Stage 4 pub light curves reproduces the shipped
Stage 5 pub depths (emcee medians, S5_emcee_fitparams_ch*.csv), per bin. usage: validate_fit.py TARGET [NPROC]"""
import glob
import os
import sys
from multiprocessing import get_context

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fitlabel import adapter, one  # noqa: E402
from rowcfg import P, R  # noqa: E402


def main():
    target = sys.argv[1]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    load, _, _ = adapter(target)
    top = f"{P}/data/inhouse_reductions/{target}/nrcalong"
    lc = load(glob.glob(f"{top}/Stage4_pub/S4_*/*/*LCData.h5")[0])
    nb = lc["flux"].shape[0]
    with get_context("fork").Pool(nproc) as pool:
        out = pool.map(one, [(target, lc["t"], lc["flux"][i], lc["err"][i], lc["ld_quad"][i]) for i in range(nb)])
    d = np.array([o[0] for o in out]) ** 2 * 1e6
    ship = np.full(nb, np.nan)
    for f in glob.glob(f"{top}/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        ch = int(f.split("_ch")[-1][:-4])
        z = pd.read_csv(f)
        row = z[z.iloc[:, 0].astype(str).str.startswith("rp")]
        ship[ch] = float(row["50th"].values[0]) ** 2 * 1e6 if "50th" in z else np.nan
    w = 0.5 * (lc["wave_low"] + lc["wave_hi"])
    diff = d - ship
    print(pd.DataFrame({"wave": w, "lsq": d.round(1), "shipped": ship.round(1), "diff": diff.round(2)}).to_string())
    ok = np.isfinite(diff)
    print("slope of lsq - shipped (unweighted):", np.polyfit(w[ok] - w[ok].mean(), diff[ok], 1)[0],
          "mean", diff[ok].mean(), "rms", diff[ok].std())
    os.makedirs(f"{R}/{target}", exist_ok=True)


if __name__ == "__main__":
    main()
