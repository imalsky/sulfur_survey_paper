"""Print the text around each stellar-activity term in one paper's text file (reading aid for the starspot check)."""

import re
import sys

TERMS = (
    r"[Ss]pot|[Ff]acul|heterogeneit|[Ss]tellar[- ]contam|contaminat\w+ (from|by|of) (the )?"
    r"(star|stellar|unocculted|host)|TLS|[Ss]tellar activ|active region|activity|Rackham et|unocculted"
)
text = re.sub(r"\s+", " ", open(sys.argv[1], errors="replace").read())
window = int(sys.argv[2]) if len(sys.argv) > 2 else 280
print(f"# {sys.argv[1]}: {len(text)} chars")
last_end = -1
for m in re.finditer(TERMS, text):
    if m.start() < last_end:
        continue
    lo, hi = max(0, m.start() - window), min(len(text), m.end() + window)
    last_end = hi
    print(f"[{m.start()}] {text[lo:hi]}\n")
