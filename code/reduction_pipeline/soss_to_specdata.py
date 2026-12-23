"""Convert exoTEDRF's SOSS Stage 3 spectra into one Eureka!-format Stage 3 run per order.

usage: soss_to_specdata.py SPECTRA TOPDIR TARGET REVISION LOG

SPECTRA is exoTEDRF 2.0.0's *_box_spectra_fullres.fits, and LOG the log of the Stage 3 that wrote it, which holds the
wavelength shift it applied. Each order the target lists in targets.toml is written to
TOPDIR/order<N>/Stage3/S3_<date>_<label>_run<k>/ap0_bg0/S3_<label>_ap0_bg0_SpecData.h5, with the driver's
STAGE3_COMPLETE file beside it, so Eureka! 1.4 Stage 4 and white_fit.py read it as they read the other modes'.
Eureka! takes a file with no data_format attribute as another pipeline's, with aperture and background
half-widths 0 (eureka/S4_generate_lightcurves/s4_meta.py, set_nonEureka_defaults), hence the folder name.
"""

import argparse
import json
import re
import time
from pathlib import Path
from typing import NamedTuple

import numpy as np
import xarray as xr
from astraeus import xarrayIO
from astropy.io import fits
from reduce import STAGE3_COMPLETE, detectors
from soss_stage123 import FIELD_STARS_RECORD

ORDERS = {"order1": 1, "order2": 2}  # a detector sub-table of a SOSS target, and the order it holds
FLUX_UNITS = "DN/s"  # exoTEDRF stage3.py format_soss_spectra
WAVE_UNITS = "microns"  # the exact string Eureka!'s limb darkening tests before converting to Angstrom
TIME_UNITS = "BMJD_TDB"  # exoTEDRF's Time is jwst's int_mid_BJD_TDB, BJD_TDB - 2400000.5, though labelled BJD
MAX_BMJD = 2.4e6  # a larger time is a full BJD, which white_fit.py would read 2400000.5 days late
AP_FOLDER = "ap0_bg0"
SHIFT_LINE = re.compile(r"Found a wavelength shift of (\S+)um")  # exoTEDRF stage3.py; the shift it then adds
INSTRUMENT = "niriss"  # Eureka!'s name; with s4_order it picks the ExoTiC-LD throughput JWST_NIRISS_SOSSo<N>


class OrderSpectra(NamedTuple):
    """One order's spectra, by increasing wavelength; columns with no data dropped."""

    wave: np.ndarray  # [nx] um, centre of each column's wavelength bin
    flux: np.ndarray  # [nint, nx] DN/s
    err: np.ndarray  # [nint, nx] DN/s
    mask: np.ndarray  # [nint, nx] True where a point is not finite or exactly 0
    time: np.ndarray  # [nint] BMJD_TDB
    x: np.ndarray  # [nx] detector column of each spectrum point


def wave_correction(log: Path, spectra: Path, order: int) -> float:
    """Return what to add to one order's exoTEDRF 2.0.0 wavelengths, um.

    That release finds one shift on order 1 and applies it to both orders with the wrong sign (errors_found.md item
    15). This removes it and adds it with the right sign, scaled by the order's pixel size over order 1's: the shift
    is an offset of the trace in pixels. For order 1 that is minus twice the applied shift. The log is appended to by
    a rerun, so its last shift is the one in the spectra.
    """
    found = SHIFT_LINE.findall(log.read_text())
    if not found:
        raise ValueError(f"{log}: no wavelength shift logged; exoTEDRF's Stage 3 must run with its stellar model")
    applied = float(found[-1])
    with fits.open(spectra) as h:
        pixel = {o: float(np.nanmedian(h[f"Wave Up O{o}"].data[0] - h[f"Wave Low O{o}"].data[0])) for o in {1, order}}
    return -applied * (1.0 + pixel[order] / pixel[1])


def read_order(spectra: Path, order: int, correction: float) -> OrderSpectra:
    """Read one order of an exoTEDRF SOSS Stage 3 file, adding correction (um) to its wavelengths.

    A column whose wavelength is not finite, or whose flux is exactly 0 in every integration (outside the box
    extraction), is dropped. Wavelength decreases with column on the detector; the arrays are sorted to increasing
    wavelength, and x keeps each point's detector column.
    """
    with fits.open(spectra) as h:
        low = np.asarray(h[f"Wave Low O{order}"].data, dtype=np.float64)
        up = np.asarray(h[f"Wave Up O{order}"].data, dtype=np.float64)
        flux = np.asarray(h[f"Flux O{order}"].data, dtype=np.float64)
        err = np.asarray(h[f"Flux Err O{order}"].data, dtype=np.float64)
        t = np.asarray(h["Time"].data, dtype=np.float64)
    if not (np.array_equal(low, low[:1].repeat(len(low), 0), equal_nan=True)
            and np.array_equal(up, up[:1].repeat(len(up), 0), equal_nan=True)):  # fmt: skip
        raise ValueError(f"{spectra}: order {order} wavelengths change between integrations; one axis is expected")
    if flux.shape != err.shape or flux.shape != (t.size, low.shape[1]):
        raise ValueError(f"{spectra}: order {order} shapes flux {flux.shape}, error {err.shape}, time {t.shape}")
    if not np.isfinite(t).all() or t.max() > MAX_BMJD or np.any(np.diff(t) <= 0):
        raise ValueError(f"{spectra}: times {t.min()}-{t.max()} must be finite, increasing BMJD (below {MAX_BMJD})")
    wave = 0.5 * (low[0] + up[0]) + correction
    keep = np.isfinite(wave) & np.logical_not((flux == 0).all(axis=0))
    if not keep.any():
        raise ValueError(f"{spectra}: order {order} has no column with a wavelength and flux")
    cols = np.flatnonzero(keep)
    cols = cols[np.argsort(wave[cols], kind="stable")]
    f, e = flux[:, cols], err[:, cols]
    mask = np.logical_not(np.isfinite(f) & np.isfinite(e)) | (f == 0)
    return OrderSpectra(wave[cols], f, e, mask, t, cols)


def to_dataset(o: OrderSpectra, order: int) -> xr.Dataset:
    """Build the Stage 3 variables Eureka! 1.4 Stage 4 reads, with its names and units.

    optspec, opterr and optmask carry a one-element order axis, which Stage 4's s4_order selects; wave_1d stays
    one-dimensional, as reduce.py write_bins reads it.
    """
    attrs = {"flux_units": FLUX_UNITS, "time_units": TIME_UNITS, "wave_units": WAVE_UNITS}
    dims = ("time", "x", "order")
    ds = xr.Dataset(
        {"optspec": (dims, o.flux[..., None], attrs), "opterr": (dims, o.err[..., None], attrs),
         "optmask": (dims, o.mask[..., None], {**attrs, "flux_units": "None"}),
         "wave_1d": (("x",), o.wave, {"wave_units": WAVE_UNITS})},
        coords={"time": ("time", o.time, {"time_units": TIME_UNITS}), "x": ("x", o.x), "order": ("order", [order])},
    )  # fmt: skip
    ds.attrs["inst"] = INSTRUMENT
    return ds


def convert_visit(spectra: Path, topdir: Path, target: str, revision: int, dets: list[str], log: Path) -> list[Path]:
    """Write the Eureka!-format Stage 3 run and STAGE3_COMPLETE file of each listed order; return the SpecData files.

    revision is the SOSS stage3_revision of targets.toml, which the driver checks before it reads the run.
    dets are the target's order sub-tables: SUBSTRIP96 holds no order 2, which exoTEDRF writes as zeros.
    log is the exoTEDRF Stage 3 log of these spectra (wave_correction).
    STAGE3_COMPLETE also gets the fits of the neighbouring stars whose light was subtracted, when there are any.
    """
    if not dets or not set(dets) <= set(ORDERS):
        raise ValueError(f"{target}: SOSS detectors {dets} must be among {sorted(ORDERS)}")
    written = []
    for det in dets:
        order = ORDERS[det]
        correction = wave_correction(log, spectra, order)
        label = f"{target.lower().replace('-', '')}_{det}"  # reduce.py load_settings names a detector's runs so
        stage3 = topdir / det / "Stage3"
        k = 1
        while (run := stage3 / f"S3_{time.strftime('%Y-%m-%d')}_{label}_run{k}").exists():
            k += 1
        (run / AP_FOLDER).mkdir(parents=True)
        out = run / AP_FOLDER / f"S3_{label}_{AP_FOLDER}_SpecData.h5"
        if not xarrayIO.writeXR(str(out), to_dataset(read_order(spectra, order, correction), order), verbose=False):
            raise OSError(f"could not write {out}")
        rec = {"target": target, "detector": det, "stage": 3, "variant": "", "stage3_revision": revision,
               "masked_columns": [], "wave_correction_um": correction}  # fmt: skip
        if (stars := spectra.with_name(FIELD_STARS_RECORD)).exists():
            rec["field_stars"] = json.loads(stars.read_text())
        (run / STAGE3_COMPLETE).write_text(json.dumps(rec) + "\n")
        written.append(out)
    return written


def main() -> None:
    """Convert one visit's spectra from the command line."""
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("spectra", type=Path)
    p.add_argument("topdir", type=Path)
    p.add_argument("target")
    p.add_argument("revision", type=int)
    p.add_argument("log", type=Path)
    a = p.parse_args()
    for out in convert_visit(a.spectra, a.topdir, a.target, a.revision, detectors(a.target), a.log):
        print(out)


if __name__ == "__main__":
    main()
