"""Print the BIC and fitted values of the white-light fits of the four baselines of run_steps.py.

usage: bic_white.py RUN_DIR

BIC = -2 lnL + k ln n from each fit's own table, as the MIRI example's bic_white.py does: lnL is the Gaussian
log-likelihood of the kept points with the fit's errors (the record fits no error multiplier), k the rows of the
fit table, n the kept points. The record's white light curve has reduced chi-square 2.5, so a second difference is
printed with the errors scaled to each fit's own scatter (as a fitted multiplier would): n ln(chi2_line / chi2) - dk
ln n. The survey's rule adds the ramp where BIC(line) - BIC(line_ramp) > 10. The record's own white-light
least-squares values come from its Stage 5 log. Run with `python -I`: the log is part of a download.
"""

import csv
import math
import pathlib
import sys

import numpy as np
from astropy.table import Table

SETUPS = ("record", "line", "line_ramp", "quad_ramp")
# quad_ramp started from the template's ramp, and from line_ramp's r0 and r1 alone: kept as records of the stalls
STALLED = ("quad_ramp_template_start", "quad_ramp_ramp_start")
RULE_THRESHOLD = 10.0  # BIC difference above which the survey's rule adds the ramp (extensive_methods.md)
RECORD_LOG = pathlib.Path(
    "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/baseline_prism/published/Stage5/"
    "S5_2024-04-29_wasp39b_nirspec_prism_run2/ap6_bg9/S5_wasp39b_nirspec_prism.log"
)
MASKED_WHITE = 906  # points masked in the record's white light curve (its mask_white; Stage 5 log)
SHOWN = ("rp", "t0", "inc", "a", "c0", "c1", "c2", "r0", "r1")


def say(message: str) -> None:
    """Print one line."""
    print(message)  # noqa: T201


def fit(run: pathlib.Path, setup: str) -> dict[str, float]:
    """Return k, n, chi2, BIC and the fitted values of one setup's white-light fit."""
    found = sorted((run / setup / "white").glob("S5_*/ap*_bg*"))
    if len(found) != 1:
        raise FileNotFoundError(f"expected one white-light fit folder under {run / setup / 'white'}, found {found}")
    with (found[0] / "S5_lsq_fitparams_white.csv").open() as f:
        values = {row["Parameter"]: float(row["Mean"]) for row in csv.DictReader(f)}
    table = Table.read(next(found[0].glob("S5_*_Table_Save_white.txt")), format="ascii.ecsv")
    columns = ("lcdata", "lcerr", "model")
    data, err, model = (np.ma.filled(np.ma.asarray(table[c], dtype=float), np.nan) for c in columns)
    keep = np.isfinite(data) & np.isfinite(err) & np.isfinite(model)
    sigma = err[keep]
    n = int(keep.sum())
    chi2 = float(np.sum(((data[keep] - model[keep]) / sigma) ** 2))
    lnl = -0.5 * chi2 - float(np.sum(np.log(sigma))) - 0.5 * n * math.log(2 * math.pi)
    return values | {"k": len(values), "n": n, "chi2": chi2, "bic": -2 * lnl + len(values) * math.log(n)}


def record_lsq() -> dict[str, float]:
    """Return the record's white-light least-squares values (the first LSQ RESULTS block of its log)."""
    lines = RECORD_LOG.read_text().splitlines()
    start = lines.index("LSQ RESULTS:")
    out = {}
    for line in lines[start + 1 :]:
        if not line.strip():
            break
        key, value = line.split(":")
        out[key.strip()] = float(value)
    chi = [ln for ln in lines[:start] if ln.startswith("Reduced Chi-squared:")]
    out["redchi2"] = float(chi[0].split(":")[1])
    return out


def main() -> None:
    """Print the table, the nesting checks and the rule's choice."""
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    run = pathlib.Path(sys.argv[1])
    r = {s: fit(run, s) for s in SETUPS}
    r |= {s: fit(run, s) for s in STALLED if (run / s).exists()}
    base = r["line"]
    if len({v["n"] for v in r.values()}) != 1:
        raise ValueError(f"the fits keep different numbers of points: {[v['n'] for v in r.values()]}")
    say("White-light least-squares fits of the record's white light curve (Powell gives no parameter errors)")
    say(f"{'setup':24} {'k':>2} {'n':>6} {'chi2':>10} {'redchi2':>7} {'BIC':>12} {'dBIC raw':>9} {'dBIC scaled':>11}")
    for s, v in r.items():
        raw = base["bic"] - v["bic"]
        scaled = v["n"] * math.log(base["chi2"] / v["chi2"]) - (v["k"] - base["k"]) * math.log(v["n"])
        say(
            f"{s:24} {v['k']:2d} {v['n']:6d} {v['chi2']:10.2f} {v['chi2'] / (v['n'] - v['k']):7.4f} "
            f"{v['bic']:12.2f} {raw:9.2f} {scaled:11.2f}"
        )
    say("dBIC = BIC(line) - BIC(setup): positive means the setup is preferred over the line")
    say("")
    say(f"{'setup':24} " + " ".join(f"{p:>13}" for p in SHOWN))
    for s, v in r.items():
        say(f"{s:24} " + " ".join(f"{v[p]:13.8g}" if p in v else f"{'-':>13}" for p in SHOWN))
    rec = record_lsq()
    say(f"{'record log':24} " + " ".join(f"{rec[p]:13.8g}" if p in rec else f"{'-':>13}" for p in SHOWN))
    redchi = r["record"]["chi2"] / (r["record"]["n"] - r["record"]["k"])
    say(f"record: our reduced chi2 {redchi:.9f}, the record's log {rec['redchi2']:.9f}")
    total = r["record"]["n"] + MASKED_WHITE
    say(
        f"record: our chi2 / ({total} - k) = {r['record']['chi2'] / (total - r['record']['k']):.9f}: the record's "
        f"Eureka! divides by all {total} points, the {MASKED_WHITE} masked ones included"
    )
    say("")
    nest = [("line", "line_ramp"), ("line_ramp", "quad_ramp"), ("line", "record"), ("record", "quad_ramp")]
    for wide, narrow in nest:
        ok = r[wide]["chi2"] >= r[narrow]["chi2"]
        say(f"nesting chi2({wide}) >= chi2({narrow}): {'yes' if ok else 'NO: the larger model stalled'}")
    for scale in ("raw", "scaled"):
        if scale == "raw":
            delta = base["bic"] - r["line_ramp"]["bic"]
        else:
            delta = base["n"] * math.log(base["chi2"] / r["line_ramp"]["chi2"]) - 2 * math.log(base["n"])
        verdict = "adds the ramp" if delta > RULE_THRESHOLD else "keeps the line only"
        say(f"rule ({scale} errors): BIC(line) - BIC(line_ramp) = {delta:.2f}, threshold 10: the rule {verdict}")


if __name__ == "__main__":
    main()
