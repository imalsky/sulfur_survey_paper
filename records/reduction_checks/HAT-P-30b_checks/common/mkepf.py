"""Write a Stage 5 EPF from the original one.

usage: mkepf.py white|spec ORIG_EPF OUT_EPF SCATTER(0|1) [WHITE_CSV]
white: the original EPF, with a free scatter_mult line if SCATTER is 1.
spec: as white, but t0, inc and a are 'fixed' at the 50th percentile of the white-light fit in WHITE_CSV
(what Eureka! does itself for 'white_fixed' parameters).
"""

import csv
import re
import sys

SCATTER_LINE = "scatter_mult  1.0  'free'  0.01  10  U"  # multiplies the light-curve errors; positive


def main() -> None:
    """Write the Stage 5 EPF named on the command line."""
    kind, orig, out, scatter = sys.argv[1:5]
    text = open(orig).read()
    if kind == "spec":
        with open(sys.argv[5]) as f:
            white = {r["Parameter"]: float(r["50th"]) for r in csv.DictReader(f)}
        for key in ("t0", "inc", "a"):
            text, n = re.subn(
                rf"^({key}\s+)\S+(\s+)'white_fixed'", rf"\g<1>{white[key]!r}\g<2>'fixed'", text, flags=re.M
            )
            if n != 1:
                raise ValueError(f"{key} line matched {n} times")
    elif kind != "white":
        raise ValueError(kind)
    if scatter == "1":
        text += "\n" + SCATTER_LINE + "\n"
    open(out, "w").write(text)


if __name__ == "__main__":
    main()
