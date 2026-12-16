"""Count regex hits per file for several named patterns."""

import glob
import re
import sys

pats = {
    "spot": r"unocculted|stellar (contamination|heterogene|inhomogene)|facula|starspot|star-spot|TLS\b|f_?het|T_?het",
    "offset": r"offset",
    "inflate": r"error inflation|jitter|inflat|error.?bar.{0,20}(scal|multipl)|10\^?b\b",
    "live": r"live ?points?|nlive|n_live",
    "guillot": r"Guillot|kappa_?IR|κIR|κ_IR|Tint|T_int|Tirr",
    "Kzz": r"Kzz|K_zz|eddy",
    "CO": r"C/O",
    "sampler": r"MultiNest|dynesty|nautilus|UltraNest|PyMultiNest|emcee",
}
files = sorted(sum((glob.glob(g) for g in sys.argv[1:]), []))
print("file".ljust(22) + "".join(k.rjust(9) for k in pats))
for f in files:
    t = open(f, encoding="utf-8", errors="replace").read()
    print(f.split("/")[-1].ljust(22) + "".join(str(len(re.findall(p, t, re.I))).rjust(9) for p in pats.values()))
