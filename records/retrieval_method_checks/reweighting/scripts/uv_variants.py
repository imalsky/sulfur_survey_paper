"""Stellar UV files for the UV check: each run's own file and the changed ones, in runs/<NAME>/uv/<variant>.txt.

    python uv_variants.py NAME [NAME ...]

base: the run's file. hi / lo: every band raised or lowered by the full scatter seen between MUSCLES stars of similar
Teff (FACTOR). fuvhi: only below 170 nm raised. nuvhi: only 170-320 nm raised. Then real stars: other MUSCLES stars
scaled to the host as the survey scales them, and the published composites where there is one.
"""
import sys
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SURVEY = REPO.parent / "sulfur_survey_paper"
sys.path.insert(0, str(SURVEY / "code/retrieval_spec_builder"))
from uv import muscles_text  # noqa: E402

MUSCLES = SURVEY / "records/planet_parameters/downloads/muscles"
PACKAGED = REPO.parent / "VULCAN-JAX/src/vulcan3/atm/stellar_flux"
EDGES_NM = (122.2, 170.0, 230.0, 320.0)
FACTOR = (10.0, 3.0, 2.5, 1.5)  # below each edge: XUV and Ly-alpha, FUV, 170-230 nm, 230-320 nm
STARS = {  # host Teff, other MUSCLES stars, published composite
    "wasp96b": (5540.0, ("toi-193",), None),
    "hd189733b": (5052.0, ("v-eps-eri", "hd97658"), "sflux-HD189_Moses11.txt"),
    "wasp15b": (6300.0, ("wasp-17",), None),
    "hatp26b": (5079.0, ("hd97658",), None),
    "wasp39b": (5485.0, ("wasp-77a",), "sflux-W39b_Tsai2023.txt"),
    "gj3470b": (3600.0, ("gj649", "gj176"), None),
    "hatp1b": (5980.0, ("wasp-127",), None),
    "hatp12b": (4650.0, ("hd40307",), None),
    "hatp30b": (6304.0, ("wasp-17",), None),
    "hd209458b": (6091.0, ("wasp-127",), None),
    "ngts2b": (6478.0, ("hd-149026",), None),
    "toi1130b": (4360.0, ("wasp-43",), None),
    "wasp107b": (4425.0, ("hat-p-12",), None),
    "wasp166b": (6050.0, ("wasp-127",), None),
    "wasp80b": (4143.0, ("gj676a",), None),
}


def factor(wl, power, on=(1, 1, 1, 1)):
    """Return the multiplier at each wavelength: FACTOR**power in the bands that are on, 1 redward of 320 nm."""
    band = np.searchsorted(EDGES_NM, wl, side="right")
    return np.append(np.where(on, np.array(FACTOR) ** power, 1.0), 1.0)[band]


for name in sys.argv[1:]:
    run = HERE / "runs" / name
    teff, stars, composite = STARS[name.split("_")[0]]
    own = REPO / yaml.safe_load((run / "vulcan_cfg.yaml").read_text())["sflux_file"]
    out = run / "uv"
    out.mkdir(exist_ok=True)
    text = own.read_text()
    (out / "base.txt").write_text(text)
    head = text.splitlines()[0]
    wl, f = np.loadtxt(own, unpack=True)
    for v, p, on in (("hi", 1, (1, 1, 1, 1)), ("lo", -1, (1, 1, 1, 1)), ("fuvhi", 1, (1, 1, 0, 0)), ("nuvhi", 1, (0, 0, 1, 1))):
        np.savetxt(out / f"{v}.txt", np.c_[wl, f * factor(wl, p, on)], fmt="%.6e", delimiter="\t", header=head[2:])
    for s in stars:
        fits = next(MUSCLES.glob(f"*multi_multi_{s}_broadband*.fits"))
        (out / f"star_{s}.txt").write_text(muscles_text(str(fits), teff))
    if composite:
        (out / "composite.txt").write_bytes((PACKAGED / composite).read_bytes())
    print(name, own.name, sorted(p.stem for p in out.glob("*.txt")))
