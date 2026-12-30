"""Write the pass-bar references of the NIRCam, MIRI, G395H and SOSS visits from their published spectra.

usage: make_references.py RAW_DIR OUT_DIR

RAW_DIR is records/published_spectra/raw and OUT_DIR is records/published_spectra/pass_bar_references. Each reference is
a CSV in the columns compare.py and reduce.py read: bin centre and edges (um), Rp/R* and its two errors.

Three kinds of source table:

- NASA Exoplanet Archive `.tbl`: CENTRALWAVELNG and BANDWIDTH (um), PL_TRANDEP and its two errors (percent). The
  archive's BANDWIDTH is a full bin width in some tables and a half width in others, so each spec names which; the
  script refuses a table whose bins then overlap, and one with many gaps. Where the two errors differ, their mean
  is taken (only the WASP-107b G395H table has any).
- Text tables of centre, half width, depth (Rp/R*)^2 and error (WASP-80b F444W and MIRI).
- Tables with no bin widths (WASP-80b F322W2 and HAT-P-12b MIRI): the
  edge between two bins is the midpoint of their centres, the outer edges lie half a spacing outside.
- CSV tables of centre, half width, depth, depth error and SOSS order (the HAT-P-12b record's transspec.csv, depth
  as a fraction; the WASP-96b SOSS file, depth in ppm): each order is one reference.
- WASP-107b MIRI (Dyrek et al. 2024): centres to 0.01 um and a width of 0.15 um, so centre +- 0.075 um leaves
  0.01 um gaps no real grid has. The edges are those of the one uniform grid whose centres round to the table's.
- HD 209458b MIRI (Chubb et al. 2026, Zenodo 20089901): the 1-leaf spectrum (leaf 3, columns 6-7 of the text
  table). The record's netCDF file holds the same bin centres and `bin_half_width`, half the span of the pixel
  centres in each bin: neighbouring spans are one pixel apart, so each edge is the middle of that gap and every
  bin keeps the record's pixels on the record's wavelength map.

A depth error becomes an Rp/R* error as err / (2 Rp/R*). Edges that miss by the rounding of the source (under
EDGE_SNAP_UM) are set to their mean; a larger gap is a real gap in the published grid and is kept.
"""

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

PERCENT = 1e-2
EDGE_SNAP_UM = 5e-5  # the archive rounds centres and widths to 5 decimals
EDGE_SNAP_4DP_UM = 1.5e-4  # a table given to 4 decimals (TOI-1130b SOSS): each edge is good to 0.75e-4 um
SOSS_ORDER_SPLIT_UM = 0.85  # TOI-1130b order 2: only bins centred below this, the order-2 fit band's upper edge
MAX_GAP_FRACTION = 0.1  # more gaps than this share of the bins means the width kind is wrong
HD189_F444W_BANDWIDTH = 0.01959  # HD 189733b: the F444W grid's bandwidth where the two grids interleave (3.89-4.00 um)
HD189_F444W_FIRST_UM = 3.89  # the interleaved rows start here
W107_MIRI_CENTRE_ROUNDING_UM = 0.005  # half the last digit: Dyrek et al. give the MIRI centres to 0.01 um
HD209_F322W2_LAST_UM = 3.82  # HD 209458b: F322W2 rows are at or below this centre, F444W at or above F444W_FIRST_UM
HD209_F444W_FIRST_UM = 4.02
ARCHIVE_PERCENT_ERRORS = ("PL_TRANDEPERR1", "PL_TRANDEPERR2")
HD209_MIRI = "zenodo_20089901_HD209458b_MIRI_ChubbGrant"
HD209_MIRI_NC = "transmission_spectrum_and_light_curves_ExoTiC_vtree2_bin0.25_utc20240111_083853.nc"
PPM = 1e-6
HATP12_SOSS = "zenodo_19356398/unpacked/Reduction/fit_lcurves/transspec.csv"  # Heinke et al. 2026 standard spectrum
WASP96_SOSS = "zenodo_17065171/WASP-96b_Zenodo/Transmission_Spectra/WASP-96b_NIRISS_SOSS_transmission_spectrum_PriorLD_Slope_R300.csv"  # noqa: E501
WASP80_EUREKA = (
    "zenodo_25105532_WASP-80b_NIRCam_MIRI_ecf/unpacked/final_EurekaResults/final_EurekaResults/EurekaSpectra"
)


def read_archive(path: Path) -> dict[str, np.ndarray]:
    """Read the columns an Archive `.tbl` needs: centre, bandwidth, depth and the two errors (depth in percent)."""
    lines = path.read_text().splitlines()
    header = next(line for line in lines if line.startswith("|"))
    pos = [m.start() for m in re.finditer(r"\|", header)]
    names = [header[pos[k] + 1 : pos[k + 1]].strip() for k in range(len(pos) - 1)]
    data = [line for line in lines if not line.startswith(("\\", "|"))]
    need = ("CENTRALWAVELNG", "BANDWIDTH", "PL_TRANDEP", *ARCHIVE_PERCENT_ERRORS)
    out = {}
    for name in need:
        i = names.index(name)
        out[name] = np.array([float(line[pos[i] : pos[i + 1]].replace("null", "nan")) for line in data])
    return out


def archive_rows(path: Path, keep: object = None) -> dict[str, np.ndarray]:
    """Archive table sorted by centre, as depth (fraction), error (fraction) and bandwidth; `keep` selects rows.

    `keep(centre, bandwidth)` returns a boolean mask. The error is the mean of the two absolute errors.
    """
    t = read_archive(path)
    order = np.argsort(t["CENTRALWAVELNG"])
    t = {k: v[order] for k, v in t.items()}
    mask = np.ones(len(order), dtype=bool) if keep is None else keep(t["CENTRALWAVELNG"], t["BANDWIDTH"])
    e1, e2 = (np.abs(t[k]) for k in ARCHIVE_PERCENT_ERRORS)
    asym = np.logical_not(np.isclose(e1, e2, rtol=0, atol=1e-9))[mask]
    return {
        "centre": t["CENTRALWAVELNG"][mask],
        "bandwidth": t["BANDWIDTH"][mask],
        "depth": t["PL_TRANDEP"][mask] * PERCENT,
        "err": 0.5 * (e1 + e2)[mask] * PERCENT,
        "asymmetric": asym,
    }


def text_rows(path: Path, columns: tuple[int, int, int, int], skiprows: int) -> dict[str, np.ndarray]:
    """Rows of a whitespace text table: centre, half width, depth (fraction) and error, in the given columns."""
    a = np.loadtxt(path, skiprows=skiprows)
    order = np.argsort(a[:, columns[0]])
    c, hw, d, e = (a[order, i] for i in columns)
    return {"centre": c, "bandwidth": 2 * hw, "depth": d, "err": e, "asymmetric": np.zeros(len(c), dtype=bool)}


def order_rows(path: Path, order: int, depth_scale: float) -> dict[str, np.ndarray]:
    """Rows of one SOSS order from a CSV of centre, half width, depth, depth error and order (`#` lines skipped).

    depth_scale turns the file's depth unit into a fraction. A header line of column names is skipped too.
    """
    a = np.genfromtxt(path, delimiter=",", comments="#")
    a = a[np.all(np.isfinite(a), axis=1)]  # the column-name line reads as nan
    a = a[a[:, 4] == order]
    if not len(a):
        raise ValueError(f"{path}: no row of order {order}")
    a = a[np.argsort(a[:, 0])]
    return {
        "centre": a[:, 0],
        "bandwidth": a[:, 1],
        "depth": a[:, 2] * depth_scale,
        "err": a[:, 3] * depth_scale,
        "asymmetric": np.zeros(len(a), dtype=bool),
    }


def midpoint_edges(centre: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Bin edges from centres alone: shared edges at the midpoints, outer edges half a spacing outside."""
    mid = 0.5 * (centre[1:] + centre[:-1])
    lo = np.concatenate([[centre[0] - (mid[0] - centre[0])], mid])
    hi = np.concatenate([mid, [centre[-1] + (centre[-1] - mid[-1])]])
    return lo, hi


def uniform_grid_rows(rows: dict[str, np.ndarray], rounding: float, what: str) -> dict[str, np.ndarray]:
    """Rows with the edges of the uniform grid whose centres round to the table's (within `rounding`, um).

    Every pair of centres bounds the step; the step is the middle of the range all pairs allow, and the start the
    middle of the range all centres then allow. Refused when no uniform grid fits.
    """
    c = rows["centre"]
    i = np.arange(len(c))
    di, dc = i[None, :] - i[:, None], c[None, :] - c[:, None]
    up = di > 0
    step_lo, step_hi = np.max((dc - 2 * rounding)[up] / di[up]), np.min((dc + 2 * rounding)[up] / di[up])
    if step_lo > step_hi:
        raise ValueError(f"{what}: no uniform grid has centres that round to the table's")
    step = 0.5 * (step_lo + step_hi)
    start = 0.5 * (np.max(c - rounding - step * i) + np.min(c + rounding - step * i))
    print(f"{what}: uniform grid, step {step:.6f} um (allowed {step_lo:.6f}-{step_hi:.6f}), first centre {start:.6f}")
    return {**rows, "lo": start + step * (i - 0.5), "hi": start + step * (i + 0.5)}


def snap_edges(
    lo: np.ndarray, hi: np.ndarray, what: str, snap: float = EDGE_SNAP_UM
) -> tuple[np.ndarray, np.ndarray, list[float]]:
    """Make edges that meet within the source's rounding meet exactly; return the centres of the real gaps.

    Refuses an overlap larger than the rounding, and a table whose gaps exceed MAX_GAP_FRACTION of its bins:
    both mean the table's width is not the kind the spec says.
    """
    lo, hi = lo.copy(), hi.copy()
    mismatch = lo[1:] - hi[:-1]
    if np.any(mismatch < -snap):
        raise ValueError(f"{what}: {int(np.sum(mismatch < -snap))} bins overlap: check the width kind")
    touch = np.abs(mismatch) <= snap
    shared = 0.5 * (lo[1:] + hi[:-1])
    lo[1:][touch] = shared[touch]
    hi[:-1][touch] = shared[touch]
    gaps = [float(0.5 * (hi[i] + lo[i + 1])) for i in np.flatnonzero(~touch)]
    if len(gaps) > MAX_GAP_FRACTION * len(lo):
        raise ValueError(f"{what}: {len(gaps)} gaps in {len(lo)} bins: check the width kind")
    return lo, hi, gaps


def chubb_rows(folder: Path) -> dict[str, np.ndarray]:
    """HD 209458b MIRI 1-leaf spectrum, with `bandwidth` the full width between the pixel-gap edges."""
    a = np.loadtxt(folder / "hd209_ExoTiC_tree_four_leaf_spectra.txt", skiprows=1)
    with xr.open_dataset(folder / HD209_MIRI_NC) as f:
        centre, span = f["central_wavelength"].to_numpy(), f["bin_half_width"].to_numpy()
    if not np.array_equal(centre, a[:, 0]):
        raise ValueError(f"{folder}: the netCDF bin centres are not those of the spectrum table")
    gap = (centre[1:] - span[1:]) - (centre[:-1] + span[:-1])
    if np.any(gap <= 0):
        raise ValueError(f"{folder}: the pixel spans of neighbouring bins overlap")
    half_gap = 0.5 * np.concatenate([[gap[0]], gap, [gap[-1]]])
    lo, hi = centre - span - half_gap[:-1], centre + span + half_gap[1:]
    return {
        "centre": centre,
        "lo": lo,
        "hi": hi,
        "depth": a[:, 5],
        "err": a[:, 6],
        "asymmetric": np.zeros(len(centre), dtype=bool),
    }


def write_reference(rows: dict[str, np.ndarray], width: str, out: Path, what: str, snap: float = EDGE_SNAP_UM) -> None:
    """Write one reference CSV.

    `width` says what `bandwidth` is: full, half, none (edges from centre midpoints), or edges (the rows hold `lo`
    and `hi`).
    """
    centre = rows["centre"]
    if width == "none":
        lo, hi = midpoint_edges(centre)
    elif width == "edges":
        lo, hi = rows["lo"], rows["hi"]
    else:
        half = rows["bandwidth"] * (0.5 if width == "full" else 1.0)
        lo, hi = centre - half, centre + half
    lo, hi, gaps = snap_edges(lo, hi, what, snap)
    depth, err = rows["depth"], rows["err"]
    if np.any(depth <= 0) or np.any(err <= 0):
        raise ValueError(f"{what}: non-positive depth or error")
    radius = np.sqrt(depth)
    table = pd.DataFrame(
        {
            "wave": centre,
            "wave_low": lo,
            "wave_hig": hi,
            "rp/rs": radius,
            "rp/rs_err_low": err / (2 * radius),
            "rp/rs_err_hih": err / (2 * radius),
        }
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out, float_format="%.10g")
    n_asym = int(np.sum(rows["asymmetric"]))
    note = f", {n_asym} asymmetric errors averaged" if n_asym else ""
    gap_note = f", gaps at {', '.join(f'{g:.4f}' for g in gaps)} um" if gaps else ""
    print(f"{what}: {len(table)} bins, {lo.min():.4f}-{hi.max():.4f} um{note}{gap_note} -> {out.name}")


def split_at_largest_gap(rows: dict[str, np.ndarray]) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Split a table in two at the widest gap between neighbouring centres (the NIRSpec detector gap)."""
    cut = int(np.argmax(np.diff(rows["centre"]))) + 1
    cols = ("centre", "bandwidth", "depth", "err", "asymmetric")
    first = {k: rows[k][:cut] for k in cols}
    second = {k: rows[k][cut:] for k in cols}
    return first, second


def main() -> None:
    """Write every reference into OUT_DIR."""
    raw, out = Path(sys.argv[1]), Path(sys.argv[2])
    tbl = lambda planet, name: raw / planet / name  # noqa: E731

    # HD 209458b NIRCam: one table for both filters; the overlap rows (centres 3.86-3.99 um) go to neither.
    hd209 = tbl("HD209458b", "HD_209458_b_3.11218_5413_50.tbl")
    write_reference(
        archive_rows(hd209, lambda c, _: c <= HD209_F322W2_LAST_UM + 1e-9),
        "full",
        out / "HD209458b/F322W2_Xue.csv",
        "HD209458b F322W2",
    )
    write_reference(
        archive_rows(hd209, lambda c, _: c >= HD209_F444W_FIRST_UM - 1e-9),
        "full",
        out / "HD209458b/F444W_Xue.csv",
        "HD209458b F444W",
    )

    write_reference(chubb_rows(raw / HD209_MIRI), "edges", out / "HD209458b/MIRI_LRS_Chubb.csv", "HD209458b MIRI LRS")

    # HD 189733b NIRCam: one table, two interleaved grids at 3.89-4.00 um told apart by their bandwidth.
    hd189 = tbl("HD189733b", "HD_189733_b_3.11185_5430_1.tbl")

    def is_f444w(c: np.ndarray, bw: np.ndarray) -> np.ndarray:
        return (c >= HD189_F444W_FIRST_UM) & (np.round(bw, 5) == HD189_F444W_BANDWIDTH)

    write_reference(
        archive_rows(hd189, lambda c, bw: ~is_f444w(c, bw)), "full", out / "HD189733b/F322W2_Fu.csv", "HD189733b F322W2"
    )
    write_reference(archive_rows(hd189, is_f444w), "full", out / "HD189733b/F444W_Fu.csv", "HD189733b F444W")

    # WASP-80b: F322W2 from the archive (no bin widths); F444W and MIRI from the paper's Eureka! files.
    write_reference(
        archive_rows(tbl("WASP-80b", "WASP_80_b_3.11585_5432_1.tbl")),
        "none",
        out / "WASP-80b/F322W2_Bell.csv",
        "WASP-80b F322W2",
    )
    eureka = raw / WASP80_EUREKA
    write_reference(  # the pass-bar reference: one Eureka! reduction, as ours; F322W2_Bell.csv averages two
        text_rows(eureka / "Bell_WASP80b_F322W2_dl015_Bell_v2.dat", (0, 1, 2, 3), 1),
        "full",
        out / "WASP-80b/F322W2_Triantafillides.csv",
        "WASP-80b F322W2",
    )
    write_reference(
        text_rows(eureka / "Bell_WASP80b_F444W_dl015_Bell_v2.dat", (0, 1, 2, 3), 1),
        "full",
        out / "WASP-80b/F444W_Triantafillides.csv",
        "WASP-80b F444W",
    )
    write_reference(
        text_rows(eureka / "Bell_WASP80b_LRS_spot.txt", (0, 1, 2, 3), 1),
        "full",
        out / "WASP-80b/MIRI_LRS_Triantafillides.csv",
        "WASP-80b MIRI LRS",
    )

    # HAT-P-12b MIRI: CASCADe spectrum, no bin widths in the archive table.
    write_reference(
        archive_rows(tbl("HAT-P-12b", "HAT_P_12_b_3.10993_6155_1.tbl")),
        "none",
        out / "HAT-P-12b/MIRI_LRS_Heinke.csv",
        "HAT-P-12b MIRI LRS",
    )

    # WASP-107b: G395H (one table, split at the detector gap), the two NIRCam filters (BANDWIDTH is a half width
    # there) and MIRI LRS (BANDWIDTH is a full width).
    nrs1, nrs2 = split_at_largest_gap(archive_rows(tbl("WASP-107b", "WASP_107_b_3.12045_5452_1.tbl")))
    write_reference(nrs1, "full", out / "WASP-107b/G395H_NRS1_Sing.csv", "WASP-107b G395H NRS1")
    write_reference(nrs2, "full", out / "WASP-107b/G395H_NRS2_Sing.csv", "WASP-107b G395H NRS2")
    write_reference(
        archive_rows(tbl("WASP-107b", "WASP_107_b_3.12045_5453_2.tbl")),
        "half",
        out / "WASP-107b/F322W2_Welbanks.csv",
        "WASP-107b F322W2",
    )
    write_reference(
        archive_rows(tbl("WASP-107b", "WASP_107_b_3.12045_5453_3.tbl")),
        "half",
        out / "WASP-107b/F444W_Welbanks.csv",
        "WASP-107b F444W",
    )
    write_reference(
        uniform_grid_rows(
            archive_rows(tbl("WASP-107b", "WASP_107_b_3.12045_5285_1.tbl")),
            W107_MIRI_CENTRE_ROUNDING_UM,
            "WASP-107b MIRI LRS",
        ),
        "edges",
        out / "WASP-107b/MIRI_LRS_Dyrek.csv",
        "WASP-107b MIRI LRS",
    )

    # NIRISS SOSS, one reference per order. HAT-P-12b: the record's standard spectrum (the archive table has the same
    # centres and depths but no bin widths). WASP-96b: the R=300 file, split by its order column. The archive's
    # BANDWIDTH is a full width in the WASP-39b, WASP-166b and TOI-1130b tables (it equals the centre spacing);
    # the WASP-107b tables give none.
    for order in (1, 2):
        write_reference(
            order_rows(raw / HATP12_SOSS, order, 1.0),
            "half",
            out / f"HAT-P-12b/SOSS_order{order}_Heinke.csv",
            f"HAT-P-12b SOSS order {order}",
        )
        write_reference(
            order_rows(raw / WASP96_SOSS, order, PPM),
            "half",
            out / f"WASP-96b/SOSS_order{order}_Radica.csv",
            f"WASP-96b SOSS order {order}",
        )
    soss_archive = [
        ("WASP-39b", "WASP_39_b_3.11466_5502_2.tbl", "full", "order1_Carter"),
        ("WASP-39b", "WASP_39_b_3.11466_5502_3.tbl", "full", "order2_Carter"),
        ("WASP-166b", "WASP_166_b_3.12399_5951_2.tbl", "full", "order1_Mayo"),
        ("WASP-107b", "WASP_107_b_3.12045_6189_2.tbl", "none", "order1_Krishnamurthy"),
        ("WASP-107b", "WASP_107_b_3.12045_6189_1.tbl", "none", "order2_Krishnamurthy"),
    ]
    # LTT 9779b: both orders in one table, which meet at the order-2 fit band's upper edge.
    ltt = tbl("LTT9779b", "LTT_9779_b_3.12596_5328_1.tbl")
    for tag, keep in (
        ("order1_Radica", lambda c, _: c > SOSS_ORDER_SPLIT_UM),
        ("order2_Radica", lambda c, _: c < SOSS_ORDER_SPLIT_UM),
    ):
        write_reference(archive_rows(ltt, keep), "full", out / f"LTT9779b/SOSS_{tag}.csv", f"LTT9779b SOSS {tag}")
    # TOI-1130b: columns to 4 decimals. Order 2 has two bins; the second (0.83-1.02 um) is outside the order-2 fit
    # band (0.63-0.85 um), so only the first is kept.
    toi = tbl("TOI-1130b", "TOI_1130_b_3.12513_6013_1.tbl")
    write_reference(archive_rows(toi), "full", out / "TOI-1130b/SOSS_order1_Barat.csv", "TOI-1130b SOSS order 1",
                    EDGE_SNAP_4DP_UM)  # fmt: skip
    toi2 = archive_rows(tbl("TOI-1130b", "TOI_1130_b_3.12513_6013_2.tbl"), lambda c, _: c < SOSS_ORDER_SPLIT_UM)
    write_reference(toi2, "full", out / "TOI-1130b/SOSS_order2_Barat.csv", "TOI-1130b SOSS order 2", EDGE_SNAP_4DP_UM)
    for planet, name, width, tag in soss_archive:
        write_reference(
            archive_rows(tbl(planet, name)), width, out / f"{planet}/SOSS_{tag}.csv", f"{planet} SOSS {tag}"
        )


if __name__ == "__main__":
    main()
