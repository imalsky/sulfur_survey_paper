"""Light of neighbouring stars on a NIRISS SOSS frame: fitted in the deep frame, so that it can be subtracted.

A star's light is the target's own trace, moved by the star's offset and multiplied by the ratio of the two stars'
PHOENIX spectra (after Holmberg & Madhusudhan 2023, arXiv:2306.04676). Its offset and brightness are fitted beside
the target's trace. Method, limits and results: notes.md "Light of neighbouring stars on the SOSS trace".

usage, to remake the two tables in templates/SOSS/:
  soss_field_stars.py profiles OUT DEEP_FRAME CENTROIDS [DEEP_FRAME CENTROIDS ...]
  soss_field_stars.py spectra OUT PHOENIX_DIR GAIA_RP_TABLE
"""

import logging
import sys
import warnings
from pathlib import Path
from typing import Any, NamedTuple

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d, map_coordinates
from scipy.optimize import minimize

TEMPLATES = Path(__file__).resolve().parent / "templates" / "SOSS"
PROFILES = TEMPLATES / "clean_trace_profiles.csv"  # mean trace of visits with no star beside it
SPECTRA = TEMPLATES / "phoenix_rp_spectra.csv"  # PHOENIX spectra of unit mean flux in the Gaia RP band

FRAME = (256, 2048)  # SUBSTRIP256 rows, columns; SUBSTRIP96 lacks the orders 2 and 3 the model needs
EDGE = 5  # exoTEDRF's bad-pixel step sets the top 5 rows and the first and last 5 columns to 0
PAD = 420  # rows above and columns right of the frame to which the target's image is continued: all of its light
ORDERS = (1, 2, 3)
TRACE_HALF = 45  # px: light farther than this from every trace is not part of the target's image
MIN_CURVE = 200  # fewest traced columns for that cubic
PROFILE_COLUMN = {1: 2030, 2: 1500, 3: 500}  # near each order's blue end: this profile continues the order
PROFILE_COLUMNS = 6  # columns on either side of it in the median
CURVE_COLUMN = {1: 1500, 2: 1200, 3: 350}  # a cubic through the trace from here on continues it past the frame

BOX_HALF = 17.5  # px: half of the 35-pixel extraction box
U = np.arange(-60, 61)  # rows from the order-1 trace at which profiles are read
# Columns whose profiles are combined by a median. The star's trace crosses rows as the column changes: medians over 64
# columns put a synthetic star up to 18 px wrong along the trace and 1 % too bright, over 8 columns 0.2 px and 0.3 %.
CHUNK = 8
CHUNK_STARTS = np.arange(16, 2000, CHUNK)
BLOCK = 64  # columns of one row of the clean trace table, and of one piece in the resampling for the errors
BLOCK_STARTS = np.arange(16, 2000, BLOCK)
CORE = 14  # px: rows this close to the order-1 trace are left out of the fit, so the target's core is never fitted
ROWS_FITTED = (-58, 40)  # rows from the order-1 trace used in the fit
ORDER2_GAP = 24  # px kept clear below the order-2 trace
MIN_ROWS = 20  # a chunk with fewer usable rows is left out
NOISE_FLOOR = 2e-5  # added to the profile (share of the box flux per row) before its square root weights the fit

SEARCH = (40.0, 12.0)  # px along and across the trace: header geometry misses by about 20 px along it
GRID = (4.0, 3.0)  # px: spacing of the first search
BRIGHTNESS = (0.5, 2.0)  # times Gaia's: a real star of known magnitude lies well inside
BOUND_MARGIN = (0.5, 0.5)  # px: an offset this close to the edge of the search is at its bound
MAX_STEPS = 400  # of the simplex search
RESAMPLES = 12  # random sets of blocks for the errors
SEED = 1

SMOOTH_R = 100  # resolving power (1/sigma) to which the spectra are smoothed
WAVE = np.geomspace(0.45, 3.2, 600)  # um: samples of the spectra table

log = logging.getLogger("soss_field_stars")


class Traces(NamedTuple):
    """The three orders over the frame's columns and PAD more; one row per order."""

    row: np.ndarray  # [3, 2048 + PAD] detector row of the trace
    wave: np.ndarray  # [3, 2048 + PAD] um
    throughput: np.ndarray  # [3, 2048 + PAD]


class Template(NamedTuple):
    """The target's image, continued past the frame's top and right edges."""

    light: np.ndarray  # [256 + PAD, 2048 + PAD] DN/s
    wave: np.ndarray  # [256 + PAD, 2048 + PAD] um, of the nearest order; 0 past the trace file's bluest wavelength


class FitData(NamedTuple):
    """Weighted profiles beside the order-1 trace, with the target's own profile and a line projected out."""

    centre: np.ndarray  # [n_column] order-1 row of each fitted column
    flux: np.ndarray  # [n_column] DN/s in the box
    columns: np.ndarray  # [n_column]
    chunks: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]  # rows used, weights, basis, residual


def read_centroids(path: Path) -> np.ndarray:
    """Return the rows of the three orders [3, 2048] from an exoTEDRF centroids file, NaN off the frame."""
    table = np.genfromtxt(path, delimiter=",", skip_header=4, dtype=float)
    if table.shape != (FRAME[1], 4) or not np.array_equal(table[:, 0], np.arange(FRAME[1])):
        raise ValueError(f"{path}: expected columns 0-{FRAME[1] - 1} with three orders, found shape {table.shape}")
    return table[:, 1:].T


def extend_traces(centroids: np.ndarray, spectrace: Path) -> Traces:
    """Continue the measured traces past the frame, with the wavelengths and throughput of the CRDS trace file.

    That file's own rows run straight past the detector, where the trace curves, so a cubic is used for the rows.
    """
    x = np.arange(FRAME[1] + PAD, dtype=float)
    out = np.full((3, len(ORDERS), x.size), np.nan)
    with fits.open(spectrace) as h:
        for i, order in enumerate(ORDERS):
            t = h["ORDER", order].data
            by_x = np.argsort(t["X"])
            wave, through = (np.interp(x, t["X"][by_x], t[k][by_x], right=np.nan) for k in ("WAVELENGTH", "THROUGHPUT"))
            seen = np.flatnonzero(np.isfinite(centroids[i]))
            curve = seen[seen > CURVE_COLUMN[order]]
            if curve.size < MIN_CURVE:
                raise ValueError(f"order {order} is traced in {curve.size} columns past {CURVE_COLUMN[order]}; "
                                 f"{MIN_CURVE} are needed to continue it past the frame")  # fmt: skip
            row = np.polyval(np.polyfit(curve, centroids[i, curve], 3), x)
            row[seen] = centroids[i, seen]
            out[:, i] = row, wave, through
    return Traces(*out)


def read_table(path: Path, first_column: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return the header row and the values of a table in templates/SOSS/, whose first column must be the one given."""
    table = np.loadtxt(path, delimiter=",")
    if table.shape[0] != first_column.size + 1 or not np.allclose(table[1:, 0], first_column, rtol=1e-5):
        raise ValueError(f"{path}: its first column is not the one this module writes; remake it (module docstring)")
    return table[0, 1:], table[1:, 1:]


def phoenix_spectrum(teff: float) -> np.ndarray:
    """Return the PHOENIX spectrum (energy flux, unit mean over the Gaia RP band) at the samples WAVE."""
    temperatures, spectra = read_table(SPECTRA, WAVE)
    if not temperatures[0] <= teff <= temperatures[-1]:
        raise ValueError(f"Teff {teff} K is outside the spectra in {SPECTRA}, {temperatures[0]}-{temperatures[-1]} K")
    return np.array([np.interp(teff, temperatures, s) for s in spectra])


def build_template(frame: np.ndarray, traces: Traces, host_teff: float) -> Template:
    """Return the target's image, continued past the frame with each order's own profile, throughput and spectrum."""
    rows = np.arange(FRAME[0] + PAD, dtype=float)[:, None]
    distance = np.abs(rows[None] - traces.row[:, None, :])
    distance[np.isnan(distance)] = np.inf
    nearest = distance.argmin(axis=0)
    light = np.zeros((FRAME[0] + PAD, FRAME[1] + PAD))
    inside = np.zeros(light.shape, dtype=bool)
    inside[: FRAME[0] - EDGE, : FRAME[1] - EDGE] = True  # the first EDGE columns stay 0: no order starts left of them
    on_trace = distance.min(axis=0) < TRACE_HALF
    light[: FRAME[0], : FRAME[1]] = np.where((inside & on_trace)[: FRAME[0], : FRAME[1]], frame, 0.0)
    offsets = np.arange(-TRACE_HALF, TRACE_HALF + 1)
    host = phoenix_spectrum(host_teff) * WAVE  # photons
    for i, order in enumerate(ORDERS):
        k0 = PROFILE_COLUMN[order]
        profile = np.median([np.interp(offsets + traces.row[i, k], rows[: FRAME[0], 0], frame[:, k], left=0, right=0)
                             for k in range(k0 - PROFILE_COLUMNS, k0 + PROFILE_COLUMNS + 1)], axis=0)  # fmt: skip
        counts = np.nan_to_num(traces.throughput[i] * np.interp(traces.wave[i], WAVE, host, left=0, right=0))
        continued = np.interp(rows - traces.row[i], offsets, profile.clip(0), left=0, right=0) * counts / counts[k0]
        light += np.where((nearest == i) & np.logical_not(inside) & np.isfinite(traces.row[i]), continued, 0.0)
    return Template(light, np.nan_to_num(np.take_along_axis(traces.wave, nearest, axis=0)))


def star_template(template: Template, star: dict[str, Any], host_teff: float) -> np.ndarray:
    """Return the target's image multiplied by star over host: PHOENIX spectra scaled to the Gaia RP magnitudes."""
    ratio = phoenix_spectrum(star["teff"]) / phoenix_spectrum(host_teff)
    ratio *= 10 ** (-0.4 * (star["rp_mag"] - star["host_rp_mag"]))
    return template.light * np.interp(template.wave, WAVE, ratio, left=0, right=0)


def star_image(light: np.ndarray, dx: float, dy: float) -> np.ndarray:
    """Return a star template moved by (dx, dy) px, on the frame [256, 2048]; 0 where exoTEDRF's frames are 0."""
    row, col = np.mgrid[: FRAME[0], : FRAME[1]].astype(float)
    image = map_coordinates(light, [row - dy, col - dx], order=1, cval=0.0)
    image[-EDGE:], image[:, :EDGE], image[:, -EDGE:] = 0.0, 0.0, 0.0
    return image


def box_sum(image: np.ndarray, centre: np.ndarray) -> np.ndarray:
    """Return the light in the extraction box about centre [2048], with partial pixels; NaN where centre is."""
    low, high = centre - BOX_HALF, centre + BOX_HALF
    row = np.arange(image.shape[0])[:, None]
    inside = np.clip(np.minimum(row + 0.5, high) - np.maximum(row - 0.5, low), 0, 1)
    return (np.nan_to_num(image) * inside).sum(axis=0)


def trace_profiles(frame: np.ndarray, centre: np.ndarray, starts: np.ndarray, width: int) -> np.ndarray:
    """Return the median order-1 profile [starts.size, U.size] of the width columns from each start.

    The values are shares of the box flux, NaN off the frame.
    """
    flux = box_sum(frame, centre)
    row = np.arange(FRAME[0])
    out = []
    for a in starts:
        lit = [k for k in range(a, a + width) if flux[k] > 0]
        if not lit:
            raise ValueError(f"no light on the order-1 trace in columns {a}-{a + width - 1}")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # rows off the frame in every column stay NaN
            out.append(np.nanmedian([np.interp(U + centre[k], row, frame[:, k], left=np.nan, right=np.nan) / flux[k]
                                     for k in lit], axis=0))  # fmt: skip
    return np.array(out)


def prepare_fit(frame: np.ndarray, centroids: np.ndarray) -> FitData:
    """Weight the profiles and project out what the target itself can make: a clean trace, its shift and a line."""
    blocks = read_table(PROFILES, BLOCK_STARTS)[1]
    middle = CHUNK_STARTS + CHUNK / 2
    clean = np.array([np.interp(middle, BLOCK_STARTS + BLOCK / 2, b) for b in blocks.T]).T
    columns = (CHUNK_STARTS[:, None] + np.arange(CHUNK)).ravel()
    order1, order2 = centroids[0], centroids[1]
    chunks = []
    for n, (a, y) in enumerate(zip(CHUNK_STARTS, trace_profiles(frame, order1, CHUNK_STARTS, CHUNK), strict=True)):
        basis = np.stack([clean[n], np.gradient(clean[n]), np.ones(U.size), U / U[-1]], axis=1)
        gap = np.nan_to_num(order2[a + CHUNK // 2] - order1[a + CHUNK // 2], nan=np.inf)
        use = (np.abs(U) > CORE) & (ROWS_FITTED[0] < U) & (min(ROWS_FITTED[1], gap - ORDER2_GAP) > U)
        use &= np.isfinite(y) & np.isfinite(basis).all(axis=1)
        if use.sum() < MIN_ROWS:
            use[:] = False
        weight = 1 / np.sqrt(y[use].clip(0) + NOISE_FLOOR)
        q = np.linalg.qr(basis[use] * weight[:, None])[0]
        residual = y[use] * weight
        chunks.append((use, weight, q, residual - q @ (q.T @ residual)))
    return FitData(order1[columns], box_sum(frame, order1)[columns], columns, chunks)


def fit_terms(data: FitData, light: np.ndarray, dx: float, dy: float) -> np.ndarray:
    """Return, for a star template at (dx, dy), each chunk's sums [n_chunk, 3]: star x data, star^2, data^2."""
    row = U[None, :] + data.centre[:, None] - dy
    col = np.broadcast_to((data.columns - dx)[:, None], row.shape)
    shares = map_coordinates(light, [row, col], order=1, cval=0.0) / data.flux[:, None]
    stars = shares.reshape(-1, CHUNK, U.size).mean(axis=1)
    out = []
    for star, (use, weight, q, residual) in zip(stars, data.chunks, strict=True):
        s = star[use] * weight
        s -= q @ (q.T @ s)
        out.append((s @ residual, s @ s, residual @ residual))
    return np.array(out)


def best_offset(data: FitData, light: np.ndarray, start: tuple[float, float], weights: np.ndarray, grid: bool) -> Any:
    """Return scipy's result for the offset of least squared residual, the brightness being solved at each offset.

    weights counts each chunk (1 for all of them, or a random resampling). With grid the search starts at the best
    point of a grid over the whole SEARCH range about start, else at start.
    """

    def cost(offset: np.ndarray) -> float:
        cross, star, own = weights @ fit_terms(data, light, offset[0], offset[1])
        return own - (cross**2 / star if star > 0 and cross > 0 else 0.0)

    points = [np.arange(c - h, c + h + 0.5 * g, g) for c, h, g in zip(start, SEARCH, GRID, strict=True)]
    first = min(((x, y) for x in points[0] for y in points[1]), key=lambda p: cost(np.array(p))) if grid else start
    simplex = np.array([first, (first[0] + 2.0, first[1]), (first[0], first[1] + 1.5)])
    return minimize(cost, first, method="Nelder-Mead",
                    options={"xatol": 0.05, "fatol": 1e-9 * cost(np.array(first)), "maxiter": MAX_STEPS,
                             "initial_simplex": simplex})  # fmt: skip


def fit_star(data: FitData, light: np.ndarray, star: dict[str, Any]) -> dict[str, Any]:
    """Fit one star's offset (px from the target) and brightness (times Gaia's); return the record of the fit.

    Raises
    ------
    RuntimeError
        The search did not converge, or the offset or brightness lies at or outside its bound.
    """
    name, start, every = star["gaia_dr3"], star["offset_px"], np.ones(len(data.chunks))
    fit = best_offset(data, light, start, every, grid=True)
    cross, square, own = every @ fit_terms(data, light, *fit.x)
    brightness = cross / square if square > 0 else 0.0
    log.info("Gaia DR3 %s: offset (%.1f, %.1f) px, predicted (%.1f, %.1f); brightness %.3f of Gaia's; squared "
             "residual %.3f of that with no star; %s", name, *fit.x, *start, brightness, fit.fun / own,
             fit.message)  # fmt: skip
    if not fit.success:
        raise RuntimeError(f"Gaia DR3 {name}: the position fit did not converge: {fit.message}")
    for axis, at, centre, half, margin in zip("xy", fit.x, start, SEARCH, BOUND_MARGIN, strict=True):
        if abs(at - centre) > half - margin:
            raise RuntimeError(f"Gaia DR3 {name}: fitted {axis} offset {at:.1f} px is at the bound of the search, "
                               f"{centre} +- {half} px; check the star's offset_px in targets.toml")  # fmt: skip
    if not BRIGHTNESS[0] < brightness < BRIGHTNESS[1]:
        raise RuntimeError(f"Gaia DR3 {name}: fitted brightness {brightness:.3f} of Gaia's is outside {BRIGHTNESS}: "
                           "the frame does not show this star as listed")  # fmt: skip
    rng = np.random.default_rng(SEED)
    drawn = []
    for _ in range(RESAMPLES):
        blocks = np.bincount(rng.integers(0, BLOCK_STARTS.size, BLOCK_STARTS.size), minlength=BLOCK_STARTS.size)
        weights = np.repeat(blocks, BLOCK // CHUNK).astype(float)
        x = best_offset(data, light, tuple(fit.x), weights, grid=False).x
        cross, square, _ = weights @ fit_terms(data, light, *x)
        drawn.append((*x, cross / square))
    error = np.std(drawn, axis=0)
    return {
        "gaia_dr3": name,
        "offset_px": [round(float(v), 2) for v in fit.x],
        "offset_error_px": [round(float(v), 2) for v in error[:2]],
        "brightness": round(float(brightness), 4),
        "brightness_error": round(float(error[2]), 4),
        "squared_residual_left": round(float(fit.fun / own), 4),  # share of that with no star
    }


def check_star(star: dict[str, Any], n_rows: int) -> None:
    """Refuse a listed star that lacks an input, or that the model cannot reach on a subarray of n_rows rows."""
    wanted = {"gaia_dr3", "rp_mag", "host_rp_mag", "teff", "offset_px", "source"}
    if set(star) != wanted:
        raise ValueError(f"field star {star.get('gaia_dr3')}: keys {sorted(star)} must be {sorted(wanted)}")
    if n_rows != FRAME[0]:
        raise ValueError(f"field star {star['gaia_dr3']}: the model needs orders 2 and 3, which a subarray of {n_rows} "
                         f"rows lacks; it runs on {FRAME[0]} rows (SUBSTRIP256) only")  # fmt: skip
    (dx, dy), (sx, sy) = star["offset_px"], SEARCH
    if dx + sx > 0 or dy - sy < -PAD:
        raise ValueError(f"field star {star['gaia_dr3']}: offset_px {star['offset_px']} must be below {-sx} px along "
                         f"the trace and above {sy - PAD} px across it: the target's image is continued only to the "
                         "right of the frame and above it")  # fmt: skip
    phoenix_spectrum(star["teff"])


def model_field_stars(
    frame: np.ndarray, centroids: np.ndarray, spectrace: Path, stars: list[dict[str, Any]], host_teff: float
) -> tuple[np.ndarray, list[dict[str, Any]]]:
    """Fit every listed star in a visit's deep frame and return their summed light and the record of each fit.

    Only the star's light is returned, and it holds none of the target's: the target's core is left out of the fit,
    its wings (a clean trace, its shift and a line) are projected out of it, and the image is a displaced copy
    whose brightness must lie within BRIGHTNESS of Gaia's. It is one image for the whole visit. It has to be
    subtracted before the 1/f step, which does not leave constant light alone (soss_stage123.py `reduce_cubes`).

    Parameters
    ----------
    frame : ndarray [256, 2048]
        Median of the out-of-transit integrations, DN/s (exoTEDRF's deepframe.fits).
    centroids : ndarray [3, 2048]
        Detector row of each order (read_centroids).
    spectrace : Path
        The CRDS SOSS trace file of the subarray.
    stars : list of dict
        The visit's field_stars of targets.toml (check_star), brightest first: each is fitted with the earlier ones
        subtracted.
    host_teff : float
        Effective temperature of the target, K.

    Returns
    -------
    image : ndarray [256, 2048]
        The stars' light, DN/s.
    records : list of dict
        One per star (fit_star).
    """
    if frame.shape != FRAME or not np.isfinite(frame).all():
        raise ValueError(f"the deep frame must be finite with shape {FRAME} (SUBSTRIP256), not {frame.shape}")
    traces = extend_traces(centroids, spectrace)
    total, records = np.zeros(FRAME), []
    for star in stars:
        left = frame - total
        light = star_template(build_template(left, traces, host_teff), star, host_teff)
        record = fit_star(prepare_fit(left, centroids), light, star)
        image = record["brightness"] * star_image(light, *record["offset_px"])
        total += image
        records.append(record)
    return total, records


def write_profiles(out: Path, visits: list[tuple[Path, Path]]) -> None:
    """Write the mean clean trace profiles of visits given as (deep frame, centroids)."""
    names = [deep.name for deep, _ in visits]
    profiles = np.mean([trace_profiles(fits.getdata(deep, 1).astype(float), read_centroids(centroids)[0],
                                       BLOCK_STARTS, BLOCK)
                        for deep, centroids in visits], axis=0)  # fmt: skip
    comment = f"""SOSS order-1 trace profiles, no neighbouring star beside the trace: mean of {" and ".join(names)}.
Shares of the 35-pixel box flux, median over {BLOCK} columns. First row: rows from the trace; first column: the first
of those columns."""
    write_table(out, U, BLOCK_STARTS, profiles, comment)


def write_spectra(out: Path, grid: Path, rp_band: Path) -> None:
    """Write the smoothed PHOENIX spectra, each divided by its photon-weighted mean over the Gaia RP band."""
    fine = np.geomspace(0.33, 3.4, 60000)  # um
    band_wave, band = np.loadtxt(rp_band, unpack=True)
    photons = np.interp(fine, band_wave / 1e4, band, left=0, right=0) * fine
    sigma = 1 / (SMOOTH_R * np.log(fine[1] / fine[0]))
    temperatures = np.arange(2500, 7000, 100)
    spectra = []
    for teff in temperatures:
        model = fits.getdata(grid / f"phoenixm00_{teff}.fits")
        flux = np.interp(fine, model["WAVELENGTH"] / 1e4, model["g45"])
        flux /= (flux * photons * fine).sum() / (photons * fine).sum()  # the samples are even in ln(wavelength)
        spectra.append(np.interp(WAVE, fine, gaussian_filter1d(flux, sigma)))
    comment = """PHOENIX energy flux (synphot grid phoenixm00: solar metallicity, log g 4.5), smoothed to R = 100 and
divided by its photon-weighted mean over the Gaia DR3 RP band (SVO Filter Profile Service). First row: Teff, K; first
column: um."""
    write_table(out, temperatures, WAVE, np.transpose(spectra), comment)


def write_table(out: Path, header: np.ndarray, first_column: np.ndarray, values: np.ndarray, comment: str) -> None:
    """Write a table read_table reads."""
    table = np.vstack([np.r_[0, header], np.column_stack([first_column, values])])
    np.savetxt(out, table, fmt="%.6g", delimiter=",", header=comment)


def main(args: list[str]) -> None:
    """Remake one of the two tables from the command line."""
    if args[:1] == ["profiles"] and len(args) >= 4 and len(args) % 2 == 0:
        write_profiles(Path(args[1]), [(Path(args[i]), Path(args[i + 1])) for i in range(2, len(args), 2)])
    elif args[:1] == ["spectra"] and len(args) == 4:
        write_spectra(*map(Path, args[1:]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
