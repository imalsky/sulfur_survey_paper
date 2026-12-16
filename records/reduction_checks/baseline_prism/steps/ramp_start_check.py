"""Compare the line_ramp channel fits started at the template's ramp with those started at line_ramp's white ramp.

usage: ramp_start_check.py RUN_DIR

Both runs fit the same channels with the same model, data and fixed orbit (line_ramp's own white-light fit); only the
start values of r0 and r1 differ: template 0 and 14 per day (RUN_DIR/line_ramp/s12_n1_k00/), line_ramp's white-light
values (RUN_DIR/line_ramp/s12_n4_k*_rampwhite/). Per channel: depth, r0, r1 and chi-square (from the Table_Save files)
of each, and the differences. A chi-square lower by more than TIE marks the better start. Run with `python -I`.
"""

import csv
import pathlib
import sys

import numpy as np
from astropy.table import Table

TIE = 0.1  # chi-square difference below which two minima count as the same
PPM = 1e6


def say(message: str) -> None:
    """Print one line."""
    print(message)  # noqa: T201


def fits(folders: list[pathlib.Path]) -> dict[int, dict[str, float]]:
    """Return {channel: fitted values and "chi2"} from the fit tables and Table_Save files under the folders."""
    out = {}
    for folder in folders:
        for table in folder.glob("S5_*/ap6_bg9/S5_lsq_fitparams_ch*.csv"):
            ch = table.stem.rsplit("_ch", 1)[1]
            with table.open() as f:
                v = {r["Parameter"]: float(r["Mean"]) for r in csv.DictReader(f)}
            t = Table.read(next(table.parent.glob(f"S5_*_Table_Save_ch{ch}.txt*")), format="ascii.ecsv")
            cols = (np.ma.filled(np.ma.asarray(t[c], dtype=float), np.nan) for c in ("lcdata", "lcerr", "model"))
            data, err, model = cols
            keep = np.isfinite(data) & np.isfinite(err) & np.isfinite(model)
            v["chi2"] = float(np.sum(((data[keep] - model[keep]) / err[keep]) ** 2))
            out[int(ch)] = v
    return out


def main() -> None:
    """Print the comparison."""
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    run = pathlib.Path(sys.argv[1]) / "line_ramp"
    a = fits([run / "s12_n1_k00"])
    b = fits(sorted(run.glob("s12_n4_k*_rampwhite")))
    if set(a) != set(b) or not a:
        raise SystemExit(f"the two runs hold different channels: {sorted(a)} and {sorted(b)}")
    say("line_ramp channels: template start (r0 0, r1 14) against white start; dchi2 = white - template")
    heads = ("ch", "depth_t", "r0_t", "r1_t", "depth_w", "r0_w", "r1_w", "ddepth", "dchi2")
    say(" ".join(f"{h:>{w}}" for h, w in zip(heads, (4, 8, 8, 6, 8, 8, 6, 7, 7), strict=True)))
    dd, dc = [], []
    for c in sorted(a):
        x, y = a[c], b[c]
        dd.append((y["rp"] ** 2 - x["rp"] ** 2) * PPM)
        dc.append(y["chi2"] - x["chi2"])
        say(
            f"{c:4d} {x['rp'] ** 2 * PPM:8.0f} {x['r0']:8.5f} {x['r1']:6.2f} {y['rp'] ** 2 * PPM:8.0f} "
            f"{y['r0']:8.5f} {y['r1']:6.2f} {dd[-1]:+7.1f} {dc[-1]:+7.2f}"
        )
    dd, dc = np.array(dd), np.array(dc)
    say(
        f"white start lower chi2 in {int((dc < -TIE).sum())}, tie (|dchi2| <= {TIE}) in {int((abs(dc) <= TIE).sum())}, "
        f"higher in {int((dc > TIE).sum())} of {dc.size} channels"
    )
    say(f"depth white minus template: mean {dd.mean():+.1f}, rms {dd.std():.1f}, largest |d| {abs(dd).max():.1f} ppm")


if __name__ == "__main__":
    main()
