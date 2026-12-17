"""Fit the record's published light curves with the driver's own Stage 5 (pub grid, our orbit, ramp and files).

usage: reffit_driver.py FAKE_TOPDIR
Copies the target's orbit.json, bins_pub.txt and Stage4_pub run into FAKE_TOPDIR, replaces each pub channel's flux,
error and mask with the record's channel of the same order (normalised to our median, masked where the record has
no value), and runs reduce.run_s5 there with topdir_of pointed at FAKE_TOPDIR.
"""
import pathlib
import shutil
import sys

import astraeus.xarrayIO as xrio
import h5py
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline")
import reduce  # noqa: E402

TARGET = "WASP-39b_MIRI_LRS"
REC = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/published_spectra/raw/"
                   "zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/"
                   "Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves")
src, fake = reduce.topdir_of(TARGET), pathlib.Path(sys.argv[1])
(fake / "mirimage").mkdir(parents=True)
(fake / "logs").mkdir()
shutil.copy(src / "orbit.json", fake / "orbit.json")
shutil.copy(src / "mirimage" / "bins_pub.txt", fake / "mirimage" / "bins_pub.txt")
shutil.copytree(src / "mirimage" / "Stage4_pub", fake / "mirimage" / "Stage4_pub")
lc_path = reduce.lc_file(fake, "mirimage", "pub")
OWN = len(sys.argv) > 2 and "own" in sys.argv[2].split(",")  # keep our own light curves; change the fit only
if not OWN:
    with xrio.readXR(lc_path) as opened:
        lc = opened.load()
    data, err, mask = lc["data"].values.copy(), lc["err"].values.copy(), lc["mask"].values.copy()
    with h5py.File(REC / "Eureka!_reduction-spectroscopic-light-curves.h5") as s:
        rtime = s["time"][()]
        t = np.asarray(lc.time) + 2400000.5
        idx = np.abs(t[:, None] - rtime[None, :]).argmin(axis=1)
        near = np.abs(t - rtime[idx]) * 86400 < 1.0
        n = lc.data.shape[0]
        for i in range(n):
            f, fe = s[f"f_{i:04d}"][()][idx], s[f"fe_{i:04d}"][()][idx]
            keep = near & np.isfinite(f) & np.isfinite(fe)
            scale = np.nanmedian(data[i][keep]) / np.median(f[keep])
            data[i] = np.where(keep, f * scale, np.nan)
            err[i] = np.where(keep, fe * scale, np.nan)
            mask[i] = np.logical_not(keep)
            print(f"channel {i}: {int(keep.sum())} record points kept of {t.size}", flush=True)
    lc["data"].values[:], lc["err"].values[:], lc["mask"].values[:] = data, err, mask
    pathlib.Path(lc_path).unlink()
    if not xrio.writeXR(lc_path, lc, verbose=True):
        raise RuntimeError(f"could not write {lc_path}")
    with h5py.File(lc_path) as check:
        if not np.array_equal(check["data"][()], data, equal_nan=True):
            raise RuntimeError("the written light curves are not the record's")
reduce.topdir_of = lambda target: fake
FREE = sys.argv[2].split(",") if len(sys.argv) > 2 else []  # ld: u1, u2 free as the record; r1: ramp rate free
render = reduce.render_s5


def render_free(*args, **kw):
    """The driver's control files, with the record's free limb darkening and/or free ramp rate."""
    d = render(*args, **kw)
    epf = (d / "S5_fit_par.epf").read_text().splitlines()
    for i, line in enumerate(epf):
        w = line.split()
        if "ld" in FREE and w[:1] in (["u1"], ["u2"]):
            epf[i] = f"{w[0]}          {w[1]}   'free'   {w[1]}   0.1   N  # the record: N(table value, 0.1), recentred"
        if "r1" in FREE and w[:1] == ["r1"]:
            epf[i] = f"r1           {w[1]}   'free'   {reduce.RAMP_RATE_MIN}   {reduce.RAMP_RATE_MAX}   U"
    (d / "S5_fit_par.epf").write_text("\n".join(epf) + "\n")
    return d


reduce.render_s5 = render_free
reduce.run_s5(TARGET, "pub")
print("REFFIT_DONE", flush=True)
