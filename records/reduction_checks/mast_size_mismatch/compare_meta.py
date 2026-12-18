"""Compare two uncal files: the ASDF extension bytes (unified diff of the YAML text) and the primary/SCI header cards
that differ.
"""

import difflib
import sys

from astropy.io import fits

a, b = sys.argv[1], sys.argv[2]
with fits.open(a, memmap=True) as ha, fits.open(b, memmap=True) as hb:
    ta = bytes(ha["ASDF"].data["ASDF_METADATA"][0]).decode("latin-1")
    tb = bytes(hb["ASDF"].data["ASDF_METADATA"][0]).decode("latin-1")
    print("ASDF lengths", len(ta), len(tb))
    for line in difflib.unified_diff(ta.splitlines(), tb.splitlines(), lineterm="", n=0):
        print("ASDF", line)
    for ext in (0, "SCI", "GROUP", "INT_TIMES", "ASDF"):
        ka, kb = ha[ext].header, hb[ext].header
        for k in sorted(set(ka.keys()) | set(kb.keys())):
            va, vb = ka.get(k), kb.get(k)
            if va != vb:
                print("HDR", ext, k, repr(va), "|", repr(vb))
