"""Print lines matching a regex in a text file, with line numbers and context."""

import re
import sys

path, pattern = sys.argv[1], sys.argv[2]
context = int(sys.argv[3]) if len(sys.argv) > 3 else 1
width = int(sys.argv[4]) if len(sys.argv) > 4 else 260
lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
rx = re.compile(pattern, re.I)
shown = -1
for i, line in enumerate(lines):
    if rx.search(line):
        lo, hi = max(i - context, shown + 1), min(i + context + 1, len(lines))
        if lo > shown + 1:
            print("  --")
        for j in range(lo, hi):
            print(f"{j + 1}: {lines[j][:width]}")
        shown = hi - 1
