"""The two other ultraviolet files of WASP-80b, built as uv_variants.py builds them: the run's own light lowered by the
scatter between stars (lo), and GJ 676A's scaled to the host (gj676a).

    python <this file> OUT_DIR
"""
import re
import sys
from pathlib import Path

import numpy as np

SURVEY = Path(__file__).resolve().parents[3]
REPO = SURVEY.parent / "vulcan-retrieval"
OUT = Path(sys.argv[1]) / "files"
OUT.mkdir(parents=True, exist_ok=True)
source = (SURVEY / "records/retrieval_method_checks/reweighting/scripts/uv_variants.py").read_text()
space = {"np": np}
exec(source[source.index("EDGES_NM") : source.index("STARS =")], space)
exec(source[source.index("def factor") : source.index("for name in sys.argv")], space)
sys.path.insert(0, str(SURVEY / "code/retrieval_spec_builder"))
from uv import muscles_text  # noqa: E402

own = REPO / "data/survey/wasp80b/sflux_wasp80b_survey.txt"
text = own.read_text()
wl, f = np.loadtxt(own, unpack=True)
np.savetxt(OUT / "lo.txt", np.c_[wl, f * space["factor"](wl, -1, (1, 1, 1, 1))], fmt="%.6e", delimiter="\t", header=text.splitlines()[0][2:])
fits = next((SURVEY / "records/planet_parameters/downloads/muscles").glob("*multi_multi_gj676a_broadband*.fits"))
(OUT / "gj676a.txt").write_text(muscles_text(str(fits), 4143.0))
print(text.splitlines()[0], re.findall("Teff.*", text)[:1])
for name in ("lo", "gj676a"):
    a, b = np.loadtxt(OUT / f"{name}.txt", unpack=True)
    for lo, hi in ((0, 122), (122, 170), (170, 230), (230, 320), (320, 700)):
        band = lambda x, y: np.trapz(np.interp(g, x, y), g)  # noqa: E731
        g = np.linspace(max(lo, wl[0], a[0]), hi, 5000)
        print(name, lo, hi, f"{band(a, b) / band(wl, f):.3f}")
