"""Tabulate the NIRCam known-answer test: per case, rows per band, depth errors and their size against bin errors.

usage: summarize.py WORK_DIR OUT_CSV

Reads WORK_DIR/cases.txt (with any `_t5000` sensitivity cases listed in WORK_DIR/cases_extra.txt), the per-band CSVs
in WORK_DIR/bands/ written by stagger_truth_nircam.py, and the error files WORK_DIR/bins/<grid>_sigma.txt written by
make_bins.py. Writes one row per case to OUT_CSV; prints the compact table, the SO2-band table (band centres
3.95-4.15 um, as stagger_truth.py counts them) and how often each integration ranks best and worst.
"""

import sys
from pathlib import Path

import numpy as np

METHODS = (("written", "err_written_ppm"), ("resampled", "err_resampled_ppm"), ("stepped", "err_stepped_ppm"))
SO2_UM = (3.95, 4.15)  # stagger_truth.py SO2_UM


def stats(e: np.ndarray, sigma: np.ndarray, mid: np.ndarray, n: np.ndarray, name: str) -> dict[str, float | str]:
    """Return rms, mean, largest and largest |e|/sigma of one error set."""
    i, k = int(np.argmax(np.abs(e))), int(np.argmax(np.abs(e) / sigma))
    return {
        f"{name}_rms": float(np.sqrt(np.mean(e**2))),
        f"{name}_mean": float(e.mean()),
        f"{name}_largest": float(e[i]),
        f"{name}_largest_um": float(mid[i]),
        f"{name}_largest_rows": int(n[i]),
        f"{name}_max_over_sigma": float(np.abs(e[k]) / sigma[k]),
        f"{name}_max_over_sigma_um": float(mid[k]),
    }


def case_row(work: Path, label: str) -> dict[str, float | str]:
    """Return the summary numbers of one case."""
    b = np.genfromtxt(work / "bands" / f"{label}.csv", delimiter=",", names=True)
    s = np.loadtxt(work / "bins" / f"{label.removesuffix('_t5000')}_sigma.txt")
    sigma = np.array([s[np.argmin(np.abs(s[:, 0] - lo)), 2] for lo in b["lo_um"]])
    n, mid = b["rows_inside"].astype(int), b["mid_um"]
    so2 = (mid >= SO2_UM[0]) & (mid <= SO2_UM[1])
    out: dict[str, float | str] = {
        "case": label,
        "bands": b.size,
        "rows_min": n.min(),
        "rows_max": n.max(),
        "rows0": int(np.sum(n == 0)),
        "rows1": int(np.sum(n == 1)),
        "rows2plus": int(np.sum(n >= 2)),
        "max_row_distance_um": b["row_distance_um"].max(),
        "median_sigma_ppm": float(np.median(sigma)),
        "so2_bands": int(so2.sum()),
    }
    for name, col in (*METHODS, ("w_minus_r", None), ("mps_w_minus_r", "mps_written_minus_resampled_ppm")):
        e = b["err_written_ppm"] - b["err_resampled_ppm"] if col is None else b[col]
        out |= stats(e, sigma, mid, n, name)
        if so2.any() and col in dict(METHODS).values():
            out |= stats(e[so2], sigma[so2], mid[so2], n[so2], f"so2_{name}")
    return out


def method_text(r: dict[str, float | str], m: str) -> str:
    """Return 'rms/mean/largest@um' of one method."""
    return f"{r[f'{m}_rms']:4.1f}/{r[f'{m}_mean']:+5.2f}/{r[f'{m}_largest']:+5.1f}@{r[f'{m}_largest_um']:.3f}"


def main() -> None:
    """Write the CSV and print the tables."""
    work = Path(sys.argv[1])
    labels = [
        ln.split()[0] for f in ("cases.txt", "cases_extra.txt") for ln in (work / f).read_text().split("\n") if ln
    ]
    rows = [case_row(work, lab) for lab in labels]
    keys = sorted({k for r in rows for k in r}, key=lambda k: next(list(r).index(k) for r in rows if k in r))
    with Path(sys.argv[2]).open("w") as f:
        f.write(",".join(keys) + "\n")
        f.writelines(
            ",".join(f"{r[k]:.4g}" if isinstance(r.get(k), float) else str(r.get(k, "")) for k in keys) + "\n"
            for r in rows
        )
    w = sys.stdout.write
    w(
        f"{'case':26s} {'nbd':>4s} {'rows(0/1/2+)':14s} {'dist':>6s} {'sig':>5s} | {'A written rms/mean/max@um':26s} | "
        f"{'B resampled':26s} | {'C stepped':26s} | A/sig | {'A-B Stagger':13s} | A-B MPS host\n"
    )
    for r in rows:
        rws = f"{r['rows_min']}-{r['rows_max']}({r['rows0']}/{r['rows1']}/{r['rows2plus']})"
        w(
            f"{r['case']:26s} {r['bands']:4d} {rws:14s} {r['max_row_distance_um']:6.4f} {r['median_sigma_ppm']:5.0f} | "
            f"{method_text(r, 'written'):26s} | {method_text(r, 'resampled'):26s} | {method_text(r, 'stepped'):26s} | "
            f"{r['written_max_over_sigma']:5.2f} | {r['w_minus_r_largest']:+5.1f}@{r['w_minus_r_largest_um']:.3f} | "
            f"{r['mps_w_minus_r_largest']:+5.1f}@{r['mps_w_minus_r_largest_um']:.3f}\n"
        )
    w("\nSO2 bands (centres 3.95-4.15 um): largest |error| ppm @ um (largest |error|/sigma) for A, B, C\n")
    for r in rows:
        if "so2_written_rms" in r:
            w(
                f"{r['case']:26s} {r['so2_bands']:3d} bands | "
                + " | ".join(
                    f"{abs(r[f'so2_{m}_largest']):5.1f}@{r[f'so2_{m}_largest_um']:.3f} "
                    f"({r[f'so2_{m}_max_over_sigma']:.2f})"
                    for m, _ in METHODS
                )
                + "\n"
            )
    main_rows = [r for r in rows if not str(r["case"]).endswith("_t5000")]
    w(f"\nRanking over the {len(main_rows)} main cases (ties count for each tied method):\n")
    for what, key in (("rms", "_rms"), ("largest |error|", "_largest")):
        for side, pick in (("best", min), ("worst", max)):
            counts = dict.fromkeys((m for m, _ in METHODS), 0)
            for r in main_rows:
                vals = {m: round(abs(r[m + key]), 2) for m, _ in METHODS}
                for m in counts:
                    counts[m] += vals[m] == pick(vals.values())
            w(f"  {what:16s} {side:5s}: " + ", ".join(f"{m} {c}" for m, c in counts.items()) + "\n")


if __name__ == "__main__":
    main()
