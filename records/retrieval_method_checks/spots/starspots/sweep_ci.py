"""Case-insensitive second pass for papers where the first sweep found no stellar-contamination passage."""

import re
import sys

TERMS = (
    r"spot|facul|heterogen|stellar contam|contamination (from|by|of) (the )?(star|stellar|host)"
    r"|activ|variab|light source|magnetic|rackham"
)
NOISE = r"hot ?spot|sweet spot|red spot|spots a |interactiv|radiativ|activation|retroactiv|proactiv"
for path in sys.argv[1:]:
    text = re.sub(r"\s+", " ", open(path, errors="replace").read())
    cut = max(
        text.rfind(" References "), text.rfind(" REFERENCES ")
    )  # hits in the reference list are not the paper's tests
    body = text[:cut] if cut > len(text) // 3 else text
    hits = [
        m
        for m in re.finditer(TERMS, body, flags=re.I)
        if not re.search(NOISE, body[max(0, m.start() - 12) : m.end() + 12], flags=re.I)
    ]
    print(f"# {path.split('/')[-1]}: {len(text)} chars, body {len(body)}, {len(hits)} hits")
    last = -1
    for m in hits:
        if m.start() < last:
            continue
        last = m.end() + 130
        print(f"   [{m.start()}] {body[max(0, m.start() - 130) : m.end() + 130]}")
