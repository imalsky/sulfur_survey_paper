"""Copy the original Stage 4 folder with quadratic limb-darkening coefficients recomputed at another mu_min.

usage: mkld.py DET MU_MIN OUTDIR
Calls Eureka! 1.4's own generate_LD.exotic_ld with the Stage 4 settings of the original run and only minmu changed.
First checks that minmu = 0.2 reproduces the stored coefficients. Everything else is symlinked; LCData.h5 is copied
and its exotic-ld_quad and exotic-ld_quad_white arrays replaced.
"""

import glob
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
from eureka.S4_generate_lightcurves import generate_LD

R = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b")
APERTURE_DIR = {"nrs1": "ap4_bg8", "nrs2": "ap4_bg10"}
STAR = {"metallicity": 0.13, "teff": 6304, "logg": 4.36}  # targets.toml, as the original Stage 4
LD_DIR = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/exotic_ld_data"
REPRO_TOL = (
    1e-5  # the white band edges here come from the bin table, not the 6-decimal ECF values: 1e-6 level differences
)


class _Log:
    def writelog(self, msg, mute=False):
        print(msg)


def quad(h: h5py.File, mu_min: float, white: bool) -> np.ndarray:
    """Return the quadratic limb-darkening coefficients of the bins (or the white band) of a Stage 4 file at mu_min."""
    lo, hi = h["wave_low"][:], h["wave_hi"][:]
    meta = SimpleNamespace(
        exotic_ld_file=None,
        inst="nirspec",
        filter="G395H",
        wave_low=lo,
        wave_hi=hi,
        nspecchan=len(lo),
        wave_min=float(lo.min()),
        wave_max=float(hi.max()),
        exotic_ld_grid="stagger",
        exotic_ld_direc=LD_DIR,
        isplots_S4=1,
        minmu=mu_min,
        **STAR,
    )
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    return generate_LD.exotic_ld(meta, spec, _Log(), white=white)[1]


def main() -> None:
    """Write the Stage 4 copy with the new coefficients for the detector, mu_min and folder on the command line."""
    det, mu_min, outdir = sys.argv[1], float(sys.argv[2]), Path(sys.argv[3])
    ap = APERTURE_DIR[det]
    src = Path(glob.glob(str(R / det / "Stage4" / "S4_*"))[0])
    h5src = next((src / ap).glob("*LCData.h5"))
    with h5py.File(h5src, "r") as h:
        for white, key in ((False, "exotic-ld_quad"), (True, "exotic-ld_quad_white")):
            err = np.abs(quad(h, 0.2, white) - h[key][:]).max()
            if err > REPRO_TOL:
                raise ValueError(f"{key}: minmu 0.2 does not reproduce the stored values (max diff {err})")
        new = {"exotic-ld_quad": quad(h, mu_min, False), "exotic-ld_quad_white": quad(h, mu_min, True)}
        old = {k: h[k][:] for k in new}
    outdir.mkdir(parents=True, exist_ok=True)
    for item in src.iterdir():
        if item.name != ap:
            (outdir / item.name).symlink_to(item)
    (outdir / ap).mkdir(exist_ok=True)
    for item in (src / ap).iterdir():
        if not item.name.endswith("LCData.h5"):
            (outdir / ap / item.name).symlink_to(item)
    dst = outdir / ap / h5src.name
    shutil.copy(h5src, dst)
    with h5py.File(dst, "r+") as h:
        for k, v in new.items():
            h[k][...] = v
    print(
        det, "mu_min", mu_min, "white u1,u2 old", old["exotic-ld_quad_white"][0], "new", new["exotic-ld_quad_white"][0]
    )
    print(det, "median change u1, u2 per bin", np.median(new["exotic-ld_quad"] - old["exotic-ld_quad"], axis=0))


if __name__ == "__main__":
    main()
