"""WASP-39b SOSS order 1 for figures: the R = 100 spectrum without the bins that touch 0.973-0.990 um, where extra light beside the trace makes them
shallow. Writes SOSS_ORDER1_R100_for_plots.csv beside the spectrum, which stays as it is. The fits start at 1.02 um and read neither."""
import csv
from pathlib import Path

LO, HI = 0.973, 0.990  # um, the columns the extra light reaches (map.log, zero_from_086um.log)
D = Path(__file__).resolve().parents[4] / "data/inhouse_reductions/WASP-39b_SOSS/spectrum"
with open(D / "SOSS_ORDER1_R100.csv", newline="") as f:
    head, *rows = csv.reader(f)
low, high = head.index("wave_low"), head.index("wave_hig")
out = [r for r in rows if float(r[low]) < HI and float(r[high]) > LO]
kept = [r for r in rows if r not in out]
with open(D / "SOSS_ORDER1_R100_for_plots.csv", "w", newline="") as f:
    csv.writer(f, lineterminator="\n").writerows([head, *kept])
print(f"{len(rows)} bins, {len(kept)} kept; left out:", ", ".join(f"{r[low]}-{r[high]} um" for r in out))
