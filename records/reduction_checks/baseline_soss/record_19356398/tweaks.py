"""Compare every tweak transmission spectrum of the record with the standard one; write tweaks.csv and tweaks.log.

Reads the record's Reduction/ folder (read only) and writes beside this script. Nothing in the archive is executed:
yaml files are parsed with yaml.safe_load, notebooks are read as JSON, spectra with numpy and astropy.
Usage: python -I -B tweaks.py

difference = tweak depth - reference depth, in ppm (depth = (Rp/Rs)^2, column 3 of transspec.csv, times 1e6)
z = difference / reference depth error (column 4, in ppm)
rule 'exact': bins compared only where the wavelength centre is bit-identical to the reference bin of the same order
rule 'pixel-equiv' (informational): same order and index; accepted if the centre and half-width shifts are both
<= 2 x the largest shift between the two runs' full-resolution wavelength arrays (Stage 3 FITS), i.e. the same
pixel edges with a slightly different wavelength solution.
"""

import csv, glob, hashlib, json, os, re
from pathlib import Path

import numpy as np
import yaml
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[4]
REC = str(ROOT / "records/published_spectra/raw/zenodo_19356398/unpacked/Reduction")
OUT = str(Path(__file__).resolve().parent)
if not os.path.isdir(REC):
    raise FileNotFoundError(f"record folder not found: {REC}; unpack the Zenodo record 19356398 there")
TW = REC + "/tweaks"
STD_SPEC = REC + "/fit_lcurves/transspec.csv"
STD_FITS = REC + "/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits"
PATHKEYS = ("input_dir", "soss_background_file", "soss_timeseries", "soss_timeseries_o2", "outlier_maps", "centroids")

# name -> (spectrum, yaml or None, notebook or None, regex for notebook lines to log, Stage 3 FITS or None)
T = [
    (
        "1_f_method/scale-achromatic-window",
        TW + "/1_f_method/scale-achromatic-window/fit_lcurves/transspec.csv",
        TW + "/1_f_method/scale-achromatic-window/run_DMS.yaml",
        None,
        None,
        TW + "/1_f_method/scale-achromatic-window/pipeline_outputs_directory/Stage3/"
        "GSC 03033-00706_box_spectra_fullres.fits",
    ),
    (
        "1_f_method/scale-chromatic",
        TW + "/1_f_method/scale-chromatic/fit_lcurves/transspec.csv",
        TW + "/1_f_method/scale-chromatic/run_DMS.yaml",
        None,
        None,
        TW + "/1_f_method/scale-chromatic/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits",
    ),
    (
        "1_f_method/solve",
        TW + "/1_f_method/solve/fit_lcurves/transspec.csv",
        TW + "/1_f_method/solve/run_DMS.yaml",
        None,
        None,
        TW + "/1_f_method/solve/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits",
    ),
    (
        "1_f_stage/stage1",
        TW + "/1_f_stage/stage1/fit_lcurves/transspec.csv",
        TW + "/1_f_stage/stage1/run_DMS.yaml",
        None,
        None,
        TW + "/1_f_stage/stage1/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits",
    ),
    (
        "1_f_stage/stage2",
        TW + "/1_f_stage/stage2/fit_lcurves/transspec.csv",
        TW + "/1_f_stage/stage2/run_DMS.yaml",
        None,
        None,
        TW + "/1_f_stage/stage2/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits",
    ),
    (
        "1_f_stage/stage1/atoca",
        TW + "/1_f_stage/stage1/atoca/fit_lcurves/transspec.csv",
        TW + "/1_f_stage/stage1/atoca/run_DMS.yaml",
        None,
        None,
        TW + "/1_f_stage/stage1/atoca/pipeline_outputs_directory/Stage3/GSC 03033-00706_atoca_spectra_fullres.fits",
    ),
    (
        "1_f_stage/stage2/atoca",
        TW + "/1_f_stage/stage2/atoca/fit_lcurves/transspec.csv",
        TW + "/1_f_stage/stage2/atoca/run_DMS.yaml",
        None,
        None,
        TW + "/1_f_stage/stage2/atoca/pipeline_outputs_directory/Stage3/GSC 03033-00706_atoca_spectra_fullres.fits",
    ),
    (
        "background/differential",
        TW + "/background/differential/fit_lcurves/transspec.csv",
        TW + "/background/differential/run_DMS.yaml",
        TW + "/background/create_backgrounds.ipynb",
        r"scale_factor|xl_|yl_|step_pos",
        TW + "/background/differential/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits",
    ),
    (
        "background/custom_scale",
        TW + "/background/custom_scale/fit_lcurves/transspec.csv",
        TW + "/background/custom_scale/run_DMS.yaml",
        TW + "/background/create_backgrounds.ipynb",
        r"scale_cols_fit\[|model_quad|curve_fit|background_custom|j in range|c \+|centroids\[j",
        TW + "/background/custom_scale/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits",
    ),
    (
        "background/sigma_clip",
        TW + "/background/sigma_clip/fit_lcurves/transspec.csv",
        TW + "/background/sigma_clip/run_DMS.yaml",
        TW + "/background/create_backgrounds.ipynb",
        r"sigma=|mad_std|background_sigma|while ",
        TW + "/background/sigma_clip/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits",
    ),
    (
        "contaminants",
        TW + "/contaminants/fit_lcurves/transspec.csv",
        TW + "/contaminants/run_DMS.yaml",
        TW + "/contaminants/interpolate_contaminants.ipynb",
        r"contams|\[1[0-9]{3}, 1[0-9]{3}\]|^\s*(rx|ry|σx|σy|ry_corr) *=|new_path|badpixstep|n_ints",
        TW + "/contaminants/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits",
    ),
    (
        "aperture",
        TW + "/aperture/fit_lcurves/transspec.csv",
        TW + "/aperture/run_DMS.yaml",
        None,
        None,
        TW + "/aperture/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits",
    ),
    (
        "atoca",
        TW + "/atoca/fit_lcurves/transspec.csv",
        TW + "/atoca/run_DMS.yaml",
        None,
        None,
        TW + "/atoca/pipeline_outputs_directory/Stage3/GSC 03033-00706_atoca_spectra_fullres.fits",
    ),
    (
        "baseline/slope",
        TW + "/baseline/slope/transspec.csv",
        None,
        TW + "/baseline/fit_lcurves.ipynb",
        r"regressor_slope|theta0|x = lcurves_white|time.\]\[MASK\]",
        None,
    ),
    (
        "baseline/parabola",
        TW + "/baseline/parabola/transspec.csv",
        None,
        TW + "/baseline/fit_lcurves.ipynb",
        r"regressor_parabola|theta[01]|x\*\*2",
        None,
    ),
    (
        "baseline/pca",
        TW + "/baseline/pca/transspec.csv",
        None,
        TW + "/baseline/fit_lcurves.ipynb",
        r"regressor_pca|stability|theta0_.*pca",
        None,
    ),
    (
        "spot_model/0spot",
        TW + "/spot_model/0spot/transspec.csv",
        None,
        TW + "/spot_model/fit_lcurves.ipynb",
        r"select_waverange|pkl|priors_white\b|PRIORS_WHITE|combined",
        None,
    ),
    (
        "spot_model/1spot",
        TW + "/spot_model/1spot/transspec.csv",
        None,
        TW + "/spot_model/fit_lcurves.ipynb",
        r"priors_1spot|spotcont_p1|select_waverange",
        None,
    ),
    (
        "spot_model/2spot",
        TW + "/spot_model/2spot/transspec.csv",
        None,
        TW + "/spot_model/fit_lcurves.ipynb",
        r"priors_2spot|spotcont[12]_p1|select_waverange",
        None,
    ),
    (
        "limb_darkening/fixed+fixed",
        TW + "/limb_darkening/fixed+fixed/transspec.csv",
        None,
        TW + "/limb_darkening/fit_lcurves.ipynb",
        r"compute_ld_coeffs\(\[0|priors_white_fixed|q[12]_order|PRIORS_SPECTRAL",
        None,
    ),
    (
        "limb_darkening/free+free",
        TW + "/limb_darkening/free+free/transspec.csv",
        None,
        TW + "/limb_darkening/fit_lcurves.ipynb",
        r"priors_spectral_free_free\['q|summary_white_free|PRIORS_WHITE, time",
        None,
    ),
]

# What each tweak changed against the standard. Yaml-based entries are generated from the yaml diff (see log); the text
# below is the hand-written reading of the notebooks (cell numbers refer to the notebook named in the log).
NB_TEXT = {
    "background/custom_scale": (
        "soss_background_file -> background_custom.npy (model_background256 x a quadratic-in-column scale a*x^2+b "
        "fitted to deepstack/model column medians over columns 230-987 excluding 660-729; "
        "create_backgrounds.ipynb cells 21-29); file not on disk"
    ),
    "background/sigma_clip": (
        "soss_background_file -> background_sigma.npy (iterative 4-sigma MAD-clipped column-median background of the "
        "deepstack; create_backgrounds.ipynb cells 32-35); file not on disk"
    ),
    "background/differential": (
        "BackgroundStep differential=True in stage1_kwargs and stage2_kwargs (separate scale factors left and right "
        "of the background step; create_backgrounds.ipynb cells 9-18 illustrate it)"
    ),
    "contaminants": (
        "order-0 contaminants interpolated out of the Stage 2 badpixstep frames before extraction: columns 1394-1414 "
        "(order-1 trace) and 1195-1215 (order-2 trace), Gaussian-weighted interpolation from 5 columns each side "
        "(interpolate_contaminants.ipynb cells 5, 7, 28); stages 2,3 re-run"
    ),
    "baseline/slope": (
        "light-curve baseline: constant offset (standard) -> offset + linear term in time (juliet linear regressor, "
        "theta0 ~ N(0,0.1)) in the white and the spectral fits (fit_lcurves.ipynb cells 11-17)"
    ),
    "baseline/parabola": (
        "light-curve baseline: constant offset -> offset + linear + quadratic in time (theta0, theta1 ~ N(0,0.1)) "
        "in the white and spectral fits (fit_lcurves.ipynb cells 23-28)"
    ),
    "baseline/pca": (
        "light-curve baseline: constant offset -> offset + one regressor = column 1 of the Stage 2 stability csv "
        "(PCA of the trace; theta0 ~ N(0,0.1)) in the white and spectral fits (fit_lcurves.ipynb cells 35-41); "
        "the stability csv is not on disk"
    ),
    "spot_model/0spot": (
        "NOT the standard fit: white light curve = ONE combined curve (order 2 0.65-0.85 um + order 1 0.85-1.5 um, "
        "select_waverange only, no order-1 pixel trim), one transit/LD/noise parameter set with the order-1 priors; "
        "t0, a, b for the spectral fits from this combined fit; spectral fits otherwise as standard "
        "(fit_lcurves.ipynb cells 2, 4, 10-19)"
    ),
    "spot_model/1spot": (
        "as 0spot (combined white curve) plus one spot (juliet parameters spotx, spoty, spotrad, spotcont; priors "
        "x U[0.3,0.8], y U[-0.4,0.9], radius U[0,1], contrast U[0,1]) in the white fit; spectral fits: spot geometry "
        "fixed at the white median, only contrast free U[0,1] (fit_lcurves.ipynb cells 21-32)"
    ),
    "spot_model/2spot": (
        "as 0spot plus two spots in the white fit (spot 1 as above; spot 2 x,y U[-0.9,0.9], radius U[0,1], "
        "contrast U[0,1]); spectral fits: geometry fixed, both contrasts free U[0,1] (fit_lcurves.ipynb cells 34-45)"
    ),
    "limb_darkening/fixed+fixed": (
        "white-light limb darkening FIXED per order to ExoTiC-LD values (order 1 over 0.85-2.83 um, order 2 over "
        "0.60-0.85 um) instead of fitted q1,q2 ~ U[0,1]; spectral-bin LD fixed as standard, but t0, a, b come from "
        "this fixed-LD white fit (fit_lcurves.ipynb cells 20-31)"
    ),
    "limb_darkening/free+free": (
        "spectral-bin limb darkening FITTED (q1,q2 ~ U[0,1] per bin) instead of fixed to ExoTiC-LD; t0, a, b from "
        "the white fit of the notebook (cell 8 calls juliet_fit with the standard's out_folder and priors; the files "
        "do not say whether it reloads or refits) (fit_lcurves.ipynb cells 8, 12, 35-39)"
    ),
}
CHANGED_NOTE = {
    "1_f_method/scale-chromatic": (
        "scale-chromatic needs the 2-D (time x wavelength) timeseries estimate, so soss_timeseries/_o2 also change"
    ),
    "1_f_method/solve": "'solve' needs no timeseries estimate, so soss_timeseries is None",
    "1_f_stage/stage1/atoca": "two changes against the standard: 1/f stage and extraction method",
    "1_f_stage/stage2/atoca": "two changes against the standard: 1/f stage and extraction method",
    "spot_model/1spot": (
        "two changes against the standard (combined white curve and spot); the clean effect of the spot is "
        "1spot minus 0spot (second reference rows)"
    ),
    "spot_model/2spot": (
        "two changes against the standard (combined white curve and spots); the clean effect of the spots is "
        "2spot minus 0spot (second reference rows)"
    ),
}

log = []


def L(s=""):
    """Append one line to the log; return None."""
    log.append(s)


def sha(path):
    """Return the SHA-256 hex digest of the file at `path`."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def norm_path(v):
    """Return a yaml path value reduced to base names (None for unset), for comparison."""
    if v is None or (isinstance(v, str) and v.strip() == "None"):
        return None
    if isinstance(v, list):
        return [os.path.basename(x) for x in v]
    return os.path.basename(v.rstrip("/"))


def yaml_diff(path):
    """Return (differing keys as (key, standard, tweak), keys differing only in path) against the standard yaml."""
    a = yaml.safe_load(open(REC + "/run_DMS.yaml"))
    b = yaml.safe_load(open(path))
    out, path_only = [], []
    for k in sorted(set(a) | set(b)):
        va, vb = a.get(k, "<absent>"), b.get(k, "<absent>")
        if va == vb:
            continue
        if k in PATHKEYS and norm_path(va) == norm_path(vb):
            path_only.append(k)
            continue
        out.append((k, va, vb))
    return out, path_only


def load_spec(path):
    """Return the 5-column transspec.csv at `path` as an array."""
    t = np.loadtxt(path, delimiter=",")
    assert t.shape[1] == 5
    return t


def fullres_shift(fits_a, fits_b):
    """Largest |difference| of the first-row full-resolution wavelength arrays per order (finite in both)."""
    res = {}
    with fits.open(fits_a) as ha, fits.open(fits_b) as hb:
        for o, idx in ((1, (1, 2)), (2, (5, 6))):
            m = 0.0
            for i in idx:
                x, y = ha[i].data[0], hb[i].data[0]
                f = np.isfinite(x) & np.isfinite(y)
                m = max(m, float(np.abs(x[f] - y[f]).max()))
            res[o] = m
    return res


def stats(ref, tw, idx_ref, idx_tw):
    """Return the difference statistics (ppm, and in units of the reference error) of the matched bins."""
    d = (tw[idx_tw, 2] - ref[idx_ref, 2]) * 1e6
    sig = ref[idx_ref, 3] * 1e6
    z = np.abs(d) / sig
    k = int(np.argmax(z))
    return dict(
        n=len(d),
        mean=float(d.mean()),
        rms=float(np.sqrt((d**2).mean())),
        medz=float(np.median(z)),
        maxz=float(z[k]),
        wmax=float(ref[idx_ref[k], 0]),
        signed_maxz=float(d[k] / sig[k]),
    )


def match_exact(ref, tw):
    """Return the index arrays (reference, tweak) of bins whose centres are bit-identical within an order."""
    pairs_r, pairs_t = [], []
    for o in (2, 1):
        ir = np.where(ref[:, 4] == o)[0]
        it = np.where(tw[:, 4] == o)[0]
        lut = {w: j for j, w in zip(it, tw[it, 0])}
        for i in ir:
            j = lut.get(ref[i, 0])
            if j is not None:
                pairs_r.append(i)
                pairs_t.append(j)
    return np.array(pairs_r, int), np.array(pairs_t, int)


def match_pixel_equiv(ref, tw, shift):
    """Return the index arrays (reference, tweak) of index-aligned bins within the pixel-equivalence tolerance."""
    pr, pt = [], []
    for o in (2, 1):
        ir = np.where(ref[:, 4] == o)[0]
        it = np.where(tw[:, 4] == o)[0]
        if len(ir) != len(it):
            continue
        tol = 2 * shift[o]
        for i, j in zip(ir, it):
            if abs(ref[i, 0] - tw[j, 0]) <= tol and abs(ref[i, 1] - tw[j, 1]) <= tol:
                pr.append(i)
                pt.append(j)
    return np.array(pr, int), np.array(pt, int)


# ---- coverage: every transspec.csv under tweaks/ must be in the list T
found = sorted(glob.glob(TW + "/**/transspec.csv", recursive=True))
listed = sorted(t[1] for t in T)
assert found == listed, set(found) ^ set(listed)
L(f"coverage: {len(found)} transspec.csv files under tweaks/, all listed")

# ---- saved outputs of every notebook in the record
for nbp in sorted(glob.glob(REC + "/**/*.ipynb", recursive=True)):
    nbj = json.load(open(nbp))
    n_out = sum(len(c.get("outputs", [])) for c in nbj["cells"] if c["cell_type"] == "code")
    L(f"notebook {nbp[len(REC) + 1 :]}: {len(nbj['cells'])} cells, {n_out} saved outputs")
L("(no notebook carries a saved output, so no fitted value, lnZ or scale factor can be read from them)")
L(
    "pickles/npy products that the notebooks load but the archive does not contain: "
    + ", ".join(
        f
        for f in (
            "fit_lcurves/white/results.pkl",
            "fit_lcurves/spectral/results.pkl",
            "fit_lcurves/spectral/lcurves_spectral.pkl",
            "tweaks/limb_darkening/ldc_dict.pkl",
            "tweaks/background/custom_scale/background_custom.npy",
            "tweaks/background/sigma_clip/background_sigma.npy",
            "pipeline_outputs_directory/Stage2/jw01281003001_04101_00001_nis_stability.csv",
        )
        if not os.path.exists(REC + "/" + f)
    )
)

# ---- contaminated columns -> wavelengths (standard FITS: column index = detector column;
# order 1 cols 1394-1414, order 2 cols 1195-1215)
with fits.open(STD_FITS) as hh:
    for o, (c0, c1), (il, iu) in ((1, (1394, 1414), (1, 2)), (2, (1195, 1215), (5, 6))):
        wl, wu = hh[il].data[0], hh[iu].data[0]
        lo, hi = float(np.nanmin(wl[c0 : c1 + 1])), float(np.nanmax(wu[c0 : c1 + 1]))
        L(
            f"contaminated columns, order {o}: {c0}-{c1} -> wavelength {lo:.5f} to {hi:.5f} um "
            "(standard full-res arrays, column index assumed = detector column)"
        )
        CONTAM_WAVES = globals().setdefault("CONTAM_WAVES", {})
        CONTAM_WAVES[o] = (lo, hi)

std = load_spec(STD_SPEC)
std_sha = sha(STD_SPEC)
L(
    f"standard spectrum: {STD_SPEC[len(REC) + 1 :]}  rows {std.shape[0]} "
    f"(order 2: {(std[:, 4] == 2).sum()}, order 1: {(std[:, 4] == 1).sum()})  sha256 {std_sha}"
)
L("difference = tweak - reference in ppm; z = difference / reference error; medz = median |z|; maxz = max |z|")
L()

specs = {}
rows = []
for name, spec, yml, nb, rx, fitsf in T:
    specs[name] = load_spec(spec)

order_of_tweaks = [t[0] for t in T]
summary_for_rank = []

for name, spec, yml, nb, rx, fitsf in T:
    tw = specs[name]
    h = sha(spec)
    L("=" * 100)
    L(f"TWEAK {name}")
    L(f"spectrum: {spec[len(REC) + 1 :]}  sha256 {h}  identical to standard file: {h == std_sha}")
    # ---- what changed
    changed = []
    if yml:
        diff, path_only = yaml_diff(yml)
        L(f"yaml: {yml[len(REC) + 1 :]}; keys differing from the standard run_DMS.yaml after path normalisation:")
        for k, va, vb in diff:
            if k == "run_stages":
                L(
                    f"   {k}: standard {va!r} -> tweak {vb!r}  (bookkeeping: the standard Stage 1/2 outputs are "
                    "reused through link.sh symlinks; not a science setting)"
                )
                continue
            L(f"   {k}: standard {va!r} -> tweak {vb!r}")
            changed.append(f"{k}: {va!r} -> {vb!r}")
        L(f"   (path-only differences ignored, same file name: {', '.join(path_only) if path_only else 'none'})")
        # the box/atoca spectra's own fits header
    if name in NB_TEXT:
        changed.append(NB_TEXT[name])
    if name in CHANGED_NOTE:
        changed.append("NOTE: " + CHANGED_NOTE[name])
    if nb:
        L(f"notebook: {nb[len(REC) + 1 :]} -- matched source lines (cell: line):")
        nbj = json.load(open(nb))
        cnt = 0
        for ci, c in enumerate(nbj["cells"]):
            if c["cell_type"] != "code":
                continue
            for ln in "".join(c["source"]).split("\n"):
                if re.search(rx, ln):
                    L(f"   [{ci}] {ln.strip()[:170]}")
                    cnt += 1
                    if cnt >= 45:
                        break
            if cnt >= 45:
                break
    if fitsf:
        with fits.open(fitsf) as hh:
            hd = hh[0].header
            L(f"stage-3 fits header: METHOD {hd['METHOD']} WIDTH {hd['WIDTH']} DATE {hd['DATE']}")
        if hd["WIDTH"] != 35:
            changed.append(
                f"measured extraction width in the FITS header = {hd['WIDTH']} px "
                '(yaml requests "optimize"; standard 35)'
            )
        if hd["METHOD"] != "box":
            pass
    if not changed:
        changed.append("(no difference found)")
    # ---- grid
    gridinfo = "same wavelength grid as the standard (all 195 centres bit-identical)"
    exact_r, exact_t = match_exact(std, tw)
    n_exact_all = len(exact_r)
    shift = None
    if n_exact_all != std.shape[0] or tw.shape != std.shape:
        dw = np.abs(tw[:, 0] - std[:, 0]) if tw.shape == std.shape else None
        gridinfo = (
            f"DIFFERENT wavelength grid: {n_exact_all} of {std.shape[0]} bin centres bit-identical to the standard"
            + (
                f"; same-index centre shift max {dw.max():.3e} um, median {np.median(dw):.3e} um"
                if dw is not None
                else ""
            )
        )
    L("grid: " + gridinfo)
    if fitsf:
        shift = fullres_shift(STD_FITS, fitsf)
        L(
            "full-resolution wavelength arrays vs standard: "
            f"max |shift| order 1 {shift[1]:.3e} um, order 2 {shift[2]:.3e} um"
        )
    # ---- references
    refs = [("standard", std)]
    if name in ("spot_model/1spot", "spot_model/2spot"):
        refs.append(("spot_model/0spot", specs["spot_model/0spot"]))
    for refname, ref in refs:
        rules = [("exact", *match_exact(ref, tw))]
        if refname == "standard" and n_exact_all != std.shape[0]:
            assert shift is not None
            rules.append(("pixel-equiv", *match_pixel_equiv(ref, tw, shift)))
        for rule, ir, it in rules:
            if rule == "pixel-equiv" and name == "contaminants":
                for o in (1, 2):
                    lo, hi = CONTAM_WAVES[o]
                    inside = [
                        f"{ref[i, 0]:.5f}"
                        for i in range(len(ref))
                        if ref[i, 4] == o and ref[i, 0] + ref[i, 1] >= lo and ref[i, 0] - ref[i, 1] <= hi
                    ]
                    L(f"standard bins of order {o} overlapping the contaminated span {lo:.5f}-{hi:.5f} um: {inside}")
            if rule == "pixel-equiv":
                gone = [i for i in range(len(ref)) if i not in set(ir.tolist())]
                L(
                    f"pixel-equiv rule: tolerance 2 x full-res shift = {2 * shift[1]:.2e} um (order 1), "
                    f"{2 * shift[2]:.2e} um (order 2); "
                    f"{len(gone)} of {len(ref)} bins excluded"
                    + (
                        ": "
                        + ", ".join(
                            f"order {int(ref[i, 4])} {ref[i, 0]:.5f} um "
                            f"(index-aligned centre shift {tw[i, 0] - ref[i, 0]:+.2e})"
                            for i in gone
                        )
                        if gone
                        else ""
                    )
                )
            if len(ir):
                zz = np.abs(tw[it, 2] - ref[ir, 2]) / ref[ir, 3]
                big = np.argsort(-zz)[:5]
                bigs = [k for k in big if zz[k] > 3]
                if bigs:
                    parts = []
                    for k in bigs:
                        i_ref, i_tw = ir[k], it[k]
                        delta = tw[i_tw, 2] - ref[i_ref, 2]
                        parts.append(
                            f"{ref[i_ref, 0]:.4f} um (order {int(ref[i_ref, 4])}) z={delta / ref[i_ref, 3]:+.2f} "
                            f"diff={delta * 1e6:+.0f} ppm ref_err={ref[i_ref, 3] * 1e6:.0f} ppm "
                            f"tweak_err={tw[i_tw, 3] * 1e6:.0f} ppm"
                        )
                    L(f"bins with |z| > 3 (up to 5 largest) vs {refname} [{rule}]: " + "; ".join(parts))
            for oname, osel in (("all", None), ("1", 1), ("2", 2)):
                if osel is None:
                    sel = np.ones(len(ir), bool)
                else:
                    sel = ref[ir, 4] == osel if len(ir) else np.zeros(0, bool)
                a, b = ir[sel], it[sel]
                row = dict(tweak=name, reference=refname, match_rule=rule, order=oname, n_bins=len(a))
                if len(a):
                    s = stats(ref, tw, a, b)
                    row.update(
                        mean_diff_ppm=f"{s['mean']:.2f}",
                        rms_diff_ppm=f"{s['rms']:.2f}",
                        median_abs_diff_over_err=f"{s['medz']:.3f}",
                        max_abs_diff_over_err=f"{s['maxz']:.2f}",
                        wavelength_of_max_um=f"{s['wmax']:.5f}",
                    )
                    if refname == "standard" and oname == "all":
                        summary_for_rank.append((name, rule, s))
                else:
                    row.update(
                        mean_diff_ppm="",
                        rms_diff_ppm="",
                        median_abs_diff_over_err="",
                        max_abs_diff_over_err="",
                        wavelength_of_max_um="",
                    )
                row.update(
                    grid=(
                        gridinfo
                        if rule == "exact"
                        else "pixel-equiv: index-aligned, tolerance 2 x full-res wavelength shift (see tweaks.log); "
                        f"{len(ir)} of {len(ref)} bins"
                    )
                    if refname == "standard"
                    else "",
                    identical_file_to_reference=str(
                        h == (std_sha if refname == "standard" else sha(TW + "/spot_model/0spot/transspec.csv"))
                    ),
                    changed_against_standard="; ".join(changed)
                    if refname == "standard"
                    else "spot model only: 1spot/2spot minus 0spot (same combined white curve)",
                    spectrum=spec[len(REC) + 1 :],
                    sha256=h,
                )
                rows.append(row)
                if oname == "all" and len(a):
                    L(
                        f"stats vs {refname} [{rule}] order all: n={row['n_bins']} mean={row['mean_diff_ppm']} ppm "
                        f"rms={row['rms_diff_ppm']} ppm medz={row['median_abs_diff_over_err']} "
                        f"maxz={row['max_abs_diff_over_err']} at {row['wavelength_of_max_um']} um"
                    )
                elif oname == "all":
                    L(f"stats vs {refname} [{rule}] order all: n=0 (no bin matches under this rule)")
    L()

# duplicates among tweak spectra
L("=" * 100)
hs = {}
for name in order_of_tweaks:
    hs.setdefault(sha([t[1] for t in T if t[0] == name][0]), []).append(name)
dups = [v for v in hs.values() if len(v) > 1]
L(f"tweak spectra with identical file content to another tweak: {dups if dups else 'none'}")

# ranking
L("=" * 100)
L(
    "RANKING by median |difference|/standard error over all matched bins (descending); rule shown; "
    "pixel-equiv rows are informational for the four tweaks whose grid differs"
)
rk = []
for name, rule, s in summary_for_rank:
    rk.append((s["medz"], name, rule, s))
# for the differing-grid tweaks keep the pixel-equiv entry, drop the empty exact one (already skipped when n=0)
rk.sort(reverse=True)
for medz, name, rule, s in rk:
    L(
        f"{name:38s} {rule:12s} n={s['n']:3d} medz={medz:6.3f} maxz={s['maxz']:6.2f} at {s['wmax']:.4f} um  "
        f"mean={s['mean']:8.1f} ppm rms={s['rms']:8.1f} ppm"
    )

with open(OUT + "/tweaks.csv", "w", newline="") as f:
    cols = [
        "tweak",
        "reference",
        "match_rule",
        "order",
        "n_bins",
        "mean_diff_ppm",
        "rms_diff_ppm",
        "median_abs_diff_over_err",
        "max_abs_diff_over_err",
        "wavelength_of_max_um",
        "grid",
        "identical_file_to_reference",
        "changed_against_standard",
        "spectrum",
        "sha256",
    ]
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows(rows)
with open(OUT + "/tweaks.log", "w") as f:
    f.write("\n".join(log) + "\n")
print("\n".join(log[-30:]))
