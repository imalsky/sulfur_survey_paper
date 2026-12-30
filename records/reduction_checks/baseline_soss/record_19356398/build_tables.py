"""Build settings_standard.csv, bins_standard.csv and draft_vs_record.csv from the standard SOSS reduction record.

Reads the record's standard Reduction/ files (read only) and the draft run_DMS.yaml, and writes the three tables
beside this script. Nothing in the archive is executed: python files are read as text, yaml files with yaml.safe_load.
Usage: python -I -B build_tables.py <path to the draft run_DMS.yaml>
"""

import csv, json, os, re, sys
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[4]
REC = str(ROOT / "records/published_spectra/raw/zenodo_19356398/unpacked/Reduction")
OUT = str(Path(__file__).resolve().parent)
if not os.path.isdir(REC):
    raise FileNotFoundError(f"record folder not found: {REC}; unpack the Zenodo record 19356398 there")
if len(sys.argv) != 2:
    raise SystemExit("usage: python -I -B build_tables.py <path to the draft run_DMS.yaml>")
DRAFT = sys.argv[1]
if not os.path.isfile(DRAFT):
    raise FileNotFoundError(f"draft yaml not found: {DRAFT}")


def read_lines(path):
    """Return the lines of the text file at `path`."""
    with open(path, encoding="utf-8") as f:
        return f.read().split("\n")


# ----------------------------------------------------------------------------- yaml rows with line numbers
def yaml_keys_with_lines(path):
    """Return {key: line_number} for top-level `key :` lines (first occurrence)."""
    out = {}
    for n, line in enumerate(read_lines(path), 1):
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*:", line)
        if m and m.group(1) not in out:
            out[m.group(1)] = n
    return out


def yaml_sections(path):
    """Return {key: section label} from the '# ===== ... =====' comment headers."""
    sec, out = "", {}
    for line in read_lines(path):
        m = re.match(r"^#\s*=====\s*(.*?)\s*=====", line)
        if m:
            sec = m.group(1)
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*:", line)
        if m and m.group(1) not in out:
            out[m.group(1)] = sec
    return out


def fmt(v):
    """Return `v` as a string: unchanged if already a string, else its JSON text."""
    return json.dumps(v) if not isinstance(v, str) else v


rows = []  # dicts: stage, key, value, file, line, note


def add(stage, key, value, file, line, note=""):
    """Append one settings row."""
    rows.append(dict(stage=stage, key=key, value=value, file=file, line=line, note=note))


ystd = REC + "/run_DMS.yaml"
std = yaml.safe_load(open(ystd))
lines_std = yaml_keys_with_lines(ystd)
secs_std = yaml_sections(ystd)
stage_of = {
    "Key Parameters": "yaml:key",
    "Stage 1 Input Files & Parameters": "yaml:stage1",
    "Stage 2 Input Files & Parameters": "yaml:stage2",
    "Stage 3 Input Files & Parameters": "yaml:stage3",
    "Other General Parameters": "yaml:general",
}
for k, v in std.items():
    add(
        stage_of[secs_std[k]],
        k,
        fmt(v),
        "Reduction/run_DMS.yaml",
        lines_std[k],
        "string 'None' is converted to None by exoTEDRF parse_config" if v == "None" else "",
    )

# ----------------------------------------------------------------------------- settings made in code
FILES = {n: read_lines(REC + "/" + n) for n in ("run_DMS.py", "create_lcurves.py", "fit_lcurves.py")}


def code(stage, key, value, file, line, snippet, note=""):
    """Add a code-setting row after checking that `snippet` is on the stated line."""
    text = FILES[file][line - 1]
    assert snippet in text, (file, line, snippet, text)
    add(stage, key, value, "Reduction/" + file, line, note)


# run_DMS.py
code(
    "code:run_DMS",
    "CRDS_CONTEXT",
    "jwst_1293.pmap",
    "run_DMS.py",
    23,
    "jwst_1293.pmap",
    "'CUSTOM HOTFIX' forced in code; not a yaml key",
)
code(
    "code:run_DMS",
    "CRDS_PATH",
    "from yaml crds_cache_path (placeholder in the shipped file)",
    "run_DMS.py",
    35,
    "CRDS_PATH",
)
code("code:run_DMS", "CRDS_SERVER_URL", "https://jwst-crds.stsci.edu", "run_DMS.py", 36, "jwst-crds.stsci.edu")
code(
    "code:run_DMS",
    "stage1 skip list",
    "steps whose yaml value is 'skip' are skipped; OneOverFStep_grp maps to step OneOverFStep",
    "run_DMS.py",
    75,
    "steps = ['DQInitStep'",
    "Stage 1 lines 75-84; only DarkCurrentStep is skip in the standard yaml",
)
code(
    "code:run_DMS",
    "stage1 argument mapping",
    "jump_threshold -> rejection_threshold; time_jump_threshold -> time_rejection_threshold; "
    "outlier_maps -> pixel_masks; soss_background_file -> soss_background_model; "
    "other yaml keys under their own name; **stage1_kwargs",
    "run_DMS.py",
    86,
    "run_stage1(",
    "lines 86-106; exoTEDRF 2.0.0 defaults for everything not passed are not on disk",
)
code(
    "code:run_DMS",
    "stage2 skip list",
    "yaml 'skip' steps skipped; OneOverFStep_int maps to step OneOverFStep",
    "run_DMS.py",
    113,
    "steps = ['AssignWCSStep'",
    "lines 113-123; nothing is skip among the SOSS steps in the standard yaml "
    "(Extract2DStep, WaveCorrStep are NIRSpec only and read as skip)",
)
code(
    "code:run_DMS",
    "stage2 argument mapping",
    "space_outlier_threshold -> space_thresh; time_outlier_threshold -> time_thresh; "
    "outlier_maps -> pixel_masks; **stage2_kwargs",
    "run_DMS.py",
    124,
    "run_stage2(",
    "lines 124-148",
)
code(
    "code:run_DMS",
    "stage3 argument mapping",
    "extract_method, soss_specprofile, centroids, extract_width, st_teff, st_logg, st_met, planet_letter "
    "passed unchanged; **stage3_kwargs",
    "run_DMS.py",
    154,
    "run_stage3(",
    "lines 154-167",
)

# create_lcurves.py
code("code:create_lcurves", "n_ints", 254, "create_lcurves.py", 10, "n_ints = 254")
code(
    "code:create_lcurves",
    "BASELINE: integration 0 excluded",
    "BASELINE[0] = False",
    "create_lcurves.py",
    12,
    "BASELINE[0] = False",
    'comment in code: "Outlier"',
)
code(
    "code:create_lcurves",
    "BASELINE: transit excluded",
    "BASELINE[95:-52] = False (integrations 95..201 out; baseline = 1..94 and 202..253)",
    "create_lcurves.py",
    13,
    "BASELINE[95:-52] = False",
    "same numbers as yaml baseline_ints [95, -52]",
)
code(
    "code:create_lcurves",
    "spectra file",
    "Stage3/GSC 03033-00706_<method>_spectra_fullres.fits, method default 'box'",
    "create_lcurves.py",
    365,
    "_spectra_fullres.fits",
    "method read from argv[2], default at line 360",
)
code("code:create_lcurves", "resolution of binning R", 125, "create_lcurves.py", 362, "R = 125")
code(
    "code:create_lcurves",
    "order 1 pixel range kept",
    "columns 5 to -5 (drops 5 columns at each end); no wavelength cut",
    "create_lcurves.py",
    367,
    "order1=[5, -5]",
)
code(
    "code:create_lcurves",
    "order 2 wavelength range kept",
    "0.6 to 0.85 um (select_waverange keeps indices j:k, last index excluded)",
    "create_lcurves.py",
    368,
    "order2=[0.6, 0.85]",
    "select_waverange defined at lines 141-165; order-2 wave array is decreasing",
)
code(
    "code:create_lcurves",
    "bin grid",
    "ideal edges w_(i+1) = w_i (2R+1)/(2R-1) from the first pixel wavelength; "
    "each ideal edge snapped to the nearest pixel edge",
    "create_lcurves.py",
    178,
    "def nextstep",
    "specres_binner lines 167-230; snapping lines 207-214",
)
code(
    "code:create_lcurves",
    "bin flux and error",
    "flux = nansum of pixel fluxes; error = sqrt(nansum(err^2)) per bin",
    "create_lcurves.py",
    220,
    "np.nansum(flux, axis=0)",
    "error at line 221",
)
code(
    "code:create_lcurves",
    "bin wavelength",
    "centre = (low + high)/2; wave_err = (high - low)/2",
    "create_lcurves.py",
    223,
    "outwave     = (outwave_high + outwave_low) / 2",
)
code(
    "code:create_lcurves",
    "flux normalisation",
    "each bin divided by its nanmean over the BASELINE integrations; errors divided by the same scale",
    "create_lcurves.py",
    272,
    'x = spectra_["flux"][mask_baseline]',
    "lines 272-278",
)
code(
    "code:create_lcurves",
    "white light curve",
    "per order: nansum over the selected pixels (same ranges as above), then baseline-normalised",
    "create_lcurves.py",
    392,
    "make_white_lcurves(spectra)",
    "make_white_lcurves lines 285-298; white curves are summed from the pixel-range-selected full-res spectra, "
    "not from the bins",
)
code(
    "code:create_lcurves",
    "outlier clipping in this script",
    "none: no sigma-clipping or masking beyond BASELINE and the NaNs handled by nansum",
    "create_lcurves.py",
    351,
    "if __name__ == '__main__'",
    "whole main block lines 351-396; outlier handling happens only in exoTEDRF (yaml jump/outlier thresholds)",
)

# fit_lcurves.py
code(
    "code:fit_lcurves",
    "MASK (integrations fitted)",
    "all integrations except integration 0 (253 points, including in-transit and both baselines)",
    "fit_lcurves.py",
    17,
    "MASK[0] = False",
    "lines 16-19; used at lines 295-306, 331, 342, 580",
)
code(
    "code:fit_lcurves",
    "stellar radius Rs [R_sun]",
    "0.679 +/- 0.013",
    "fit_lcurves.py",
    33,
    "Rs,   ΔRs   =  0.679, 0.013",
    "comments: lines 22-23 cite the NASA Exoplanet Archive, line 31 Mancini+2018",
)
code("code:fit_lcurves", "Teff [K] (limb darkening)", "4665 +/- 45", "fit_lcurves.py", 34, "Teff, ΔTeff =  4665,  45")
code(
    "code:fit_lcurves", "logg (limb darkening)", "4.614 +/- 0.012", "fit_lcurves.py", 35, "logg, Δlogg =  4.614, 0.012"
)
code("code:fit_lcurves", "[M/H] (limb darkening)", "-0.20 +/- 0.09", "fit_lcurves.py", 36, "m_h,  Δm_h  = -0.20,  0.09")
code(
    "code:fit_lcurves",
    "eccentricity (orbit, fixed)",
    "fixed 0.0",
    "fit_lcurves.py",
    39,
    "e       = 0.0",
    "prior ecc_p1 = ['fixed', e] at line 58",
)
code(
    "code:fit_lcurves",
    "omega (orbit, fixed)",
    "fixed 90.0 deg",
    "fit_lcurves.py",
    40,
    "ω       = 90.0",
    "prior omega_p1 fixed at line 59",
)
code(
    "code:fit_lcurves",
    "semi-major axis a [au]",
    "0.03767 +/- 0.00063",
    "fit_lcurves.py",
    41,
    "a,  Δa  = 0.03767, 0.00063",
)
code("code:fit_lcurves", "inclination i [deg]", "89.10 +/- 0.24", "fit_lcurves.py", 42, "i,  Δi  = 89.10,   0.24")
code(
    "code:fit_lcurves",
    "b formula",
    "(a * cos(i) / Rs) * (1 au / 1 R_sun), propagated with the uncertainties package",
    "fit_lcurves.py",
    44,
    "b,  Δb  = unpack_ufloat(",
)
code(
    "code:fit_lcurves",
    "a/Rs formula",
    "(a / Rs) * (1 au / 1 R_sun), propagated with the uncertainties package",
    "fit_lcurves.py",
    46,
    "ar, Δar = unpack_ufloat(",
    'the code comment says "[R_sun]" and "TODO: Check unit!!!" (lines 45-46)',
)
code(
    "code:fit_lcurves",
    "orbital period P [d] (fixed)",
    "fixed 3.21305751 (sigma 1.7e-7 not used)",
    "fit_lcurves.py",
    49,
    "P,  σ_P  = 3.21305751",
    "prior P_p1 fixed at line 57; comment: Kokori+2022",
)
code(
    "code:fit_lcurves",
    "t0 literature [BJD]",
    "2456716.53270 +/- 0.00006 (defined, not used in any prior)",
    "fit_lcurves.py",
    50,
    "t0, σ_t0 = 2456716.53270",
)
code(
    "code:fit_lcurves",
    "white fit: t0_p1 prior [BMJD]",
    "uniform [60115.3, 60115.6]",
    "fit_lcurves.py",
    63,
    "PRIORS_WHITE['t0_p1']",
    "comment: wide agnostic prior; shared by both orders",
)
code(
    "code:fit_lcurves",
    "white fit: a_p1 prior [a/Rs]",
    "normal [ar, dar] (value computed from lines 41,33,46)",
    "fit_lcurves.py",
    64,
    "PRIORS_WHITE['a_p1']",
    "numbers in the computed rows below",
)
code(
    "code:fit_lcurves",
    "white fit: b_p1 prior",
    "normal [b, db] (value computed from lines 41,42,33,44)",
    "fit_lcurves.py",
    65,
    "PRIORS_WHITE['b_p1']",
)
code(
    "code:fit_lcurves",
    "white fit: p_p1 (Rp/Rs) prior, per order",
    "uniform [0.01, 0.9]",
    "fit_lcurves.py",
    70,
    "uniform",
    "one parameter per order: p_p1_order1, p_p1_order2",
)
code("code:fit_lcurves", "white fit: mdilution, per order", "fixed 1.0", "fit_lcurves.py", 71, "mdilution")
code(
    "code:fit_lcurves",
    "white fit: mflux (flux offset), per order",
    "normal [0.0, 0.1]; model scaled by 1/(1+mflux)",
    "fit_lcurves.py",
    72,
    "mflux",
    "this is the only baseline term: a constant, no slope, no regressor, no GP",
)
code(
    "code:fit_lcurves",
    "white fit: sigma_w (white jitter), per order",
    "loguniform [0.1, 10000.]",
    "fit_lcurves.py",
    73,
    "sigma_w",
    'unit ppm: stated only by a comment in plots.ipynb cell 21 ("[ppm] --> decimal"), not in the fit script',
)
code(
    "code:fit_lcurves",
    "white fit: limb darkening law",
    "quadratic (batman), parametrised by Kipping q1,q2",
    "fit_lcurves.py",
    255,
    "limb_dark = 'quadratic'",
    "used in create_lcurve (plot model); the juliet fit is parametrised by q1,q2 and the file does not name "
    "the law juliet applies",
)
code(
    "code:fit_lcurves",
    "white fit: q1, q2 per order",
    "FITTED: uniform [0, 1] each (free Kipping+2013)",
    "fit_lcurves.py",
    74,
    "q1_{order_key}",
    "q2 at line 75",
)
code(
    "code:fit_lcurves",
    "white fit: orders fitted together",
    "both orders in one juliet fit; t0, a, b shared, p, mflux, sigma_w, q1, q2 per order",
    "fit_lcurves.py",
    521,
    "juliet_fit(priors_white",
    "lines 515-523",
)
code(
    "code:fit_lcurves",
    "white fit: sampler",
    'juliet with sampler="dynesty", n_live_points 5000, dlogz 0.001, nthreads 64',
    "fit_lcurves.py",
    92,
    "N_LIVE_WHITE    = 5000",
    "sampler at line 122; dlogz default at line 109; nthreads at line 523; "
    "versions from environments/juliet-spotrod.yml",
)
code(
    "code:fit_lcurves",
    "spectral fit: t0_p1, a_p1, b_p1",
    "fixed at the median of the white-fit posterior (summary_white.loc[..., 'median'])",
    "fit_lcurves.py",
    546,
    "PRIORS_SPECTRAL['t0_p1'] = ['fixed'",
    "lines 546-548; the fitted white-light medians are not on disk",
)
code(
    "code:fit_lcurves",
    "spectral fit: P, ecc, omega",
    "fixed to the same values as the white fit",
    "fit_lcurves.py",
    77,
    "PRIORS_SPECTRAL = copy(PRIORS)",
)
code(
    "code:fit_lcurves",
    "spectral fit: p_p1 prior",
    "uniform [0.01, 0.9]",
    "fit_lcurves.py",
    83,
    "PRIORS_SPECTRAL['p_p1_spectral']",
)
code("code:fit_lcurves", "spectral fit: mdilution", "fixed 1.0", "fit_lcurves.py", 84, "mdilution_spectral")
code(
    "code:fit_lcurves",
    "spectral fit: mflux prior",
    "normal [0.0, 0.1]",
    "fit_lcurves.py",
    85,
    "mflux_spectral",
    "only baseline term: constant",
)
code(
    "code:fit_lcurves",
    "spectral fit: sigma_w prior",
    "loguniform [0.1, 10000.]",
    "fit_lcurves.py",
    86,
    "sigma_w_spectral",
)
code(
    "code:fit_lcurves",
    "spectral fit: limb darkening q1, q2",
    "FIXED per bin from ExoTiC-LD (quadratic u1,u2 converted to q1,q2)",
    "fit_lcurves.py",
    88,
    "q1_spectral",
    "assigned at lines 576-578; per-bin values are not on disk",
)
code(
    "code:fit_lcurves",
    "spectral fit: sampler",
    "juliet/dynesty, n_live_points 500, dlogz 0.001, nthreads 1 per bin, ray.init(num_cpus=16)",
    "fit_lcurves.py",
    93,
    "N_LIVE_SPECTRAL =  500",
    "ray at line 570; nthreads at line 588",
)
code(
    "code:fit_lcurves",
    "limb darkening: stellar model",
    "ExoTiC-LD (exotic-ld 3.2.0) StellarLimbDarkening(m_h, Teff, logg, 'stagger')",
    "fit_lcurves.py",
    385,
    "StellarLimbDarkening(m_h, Teff, logg, 'stagger'",
)
code(
    "code:fit_lcurves",
    "limb darkening: throughput",
    "'custom': NIRISS spectrace reference jwst_niriss_spectrace_0023.fits order 1 / order 2 THROUGHPUT",
    "fit_lcurves.py",
    361,
    "jwst_niriss_spectrace_0023.fits",
    "lines 359-362, 390-396, 406-407",
)
code(
    "code:fit_lcurves",
    "limb darkening: wavelength range per spectral bin",
    "bin [wave_low, wave_high] of each R=125 bin",
    "fit_lcurves.py",
    419,
    "compute_ld_coeffs(",
    "lines 411-428",
)
code(
    "code:fit_lcurves",
    "transit depth and error",
    "depth = mean of posterior p_p1^2; error = std of posterior p_p1^2",
    "fit_lcurves.py",
    463,
    "**2",
    "lines 463-465 (order 2), 470-475 (order 1)",
)
code(
    "code:fit_lcurves",
    "outlier clipping in the fit",
    "none in the script (no sigma-clip, no trimming beyond MASK[0])",
    "fit_lcurves.py",
    17,
    "MASK[0] = False",
    "commented-out trims MASK[:10], MASK[-10:] at lines 18-19",
)
code(
    "code:fit_lcurves",
    "transspec.csv format",
    "columns: wave centre [um], wave half-width [um], depth (Rp/Rs)^2, depth error, order; order 2 rows first",
    "fit_lcurves.py",
    606,
    "fmt = ['%.18e'",
    "assembled lines 478-504",
)

# computed (not read from a file) -- label clearly
import astropy.units as u
from uncertainties import ufloat, umath
from math import pi

Rs = ufloat(0.679, 0.013)
a = ufloat(0.03767, 0.00063)
inc = ufloat(89.10, 0.24)
fac = float(1 * u.au / u.Rsun)
b = (a * umath.cos(inc * 2 * pi / 360) / Rs) * fac
ar = (a / Rs) * fac
add(
    "computed",
    "a/Rs prior: normal(ar, dar) -- COMPUTED here, not read",
    f"{ar.nominal_value:.5f} +/- {ar.std_dev:.5f}",
    "Reduction/fit_lcurves.py",
    46,
    f"evaluated here with the file expression, astropy au/Rsun = {fac:.6f}, first-order error propagation "
    "(uncertainties package); the result is dimensionless as a/Rs should be",
)
add(
    "computed",
    "b prior: normal(b, db) -- COMPUTED here, not read",
    f"{b.nominal_value:.5f} +/- {b.std_dev:.5f}",
    "Reduction/fit_lcurves.py",
    44,
    "evaluated with the same expression",
)

# versions from the environment files
for f, pk in [
    (
        "environments/exotedrf.yml",
        [
            "exotedrf",
            "jwst",
            "stcal",
            "stdatamodels",
            "crds",
            "exotic-ld",
            "numpy",
            "scipy",
            "pastasoss",
            "applesoss",
            "batman-package",
            "dynesty",
        ],
    ),
    (
        "environments/juliet-spotrod.yml",
        ["juliet", "dynesty", "batman-package", "exotic-ld", "ray", "numpy", "scipy", "uncertainties", "spotrod"],
    ),
]:
    for n, line in enumerate(read_lines(REC + "/" + f), 1):
        m = re.match(r"^\s*-\s*([A-Za-z0-9_.\-]+)==([^\s]+)", line)
        if m and m.group(1) in pk:
            add("environment", f"{f.split('/')[1][:-4]}: {m.group(1)}", m.group(2), "Reduction/" + f, n)

# facts read from the standard Stage3 FITS primary header
from astropy.io import fits

with fits.open(REC + "/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits") as h:
    hd = h[0].header
    add(
        "data",
        "Stage3 fits header: PIPELINE / METHOD / WIDTH / DATE",
        f"{hd['PIPELINE']} / {hd['METHOD']} / {hd['WIDTH']} / {hd['DATE']}",
        "Reduction/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits",
        "primary header",
        "WIDTH 35 matches yaml extract_width",
    )
    add(
        "data",
        "Stage3 fits: integrations x pixels",
        f"{h[3].data.shape} order 1 flux; time array {h[9].data.shape}",
        "same file",
        "HDU 3 and 9",
    )

# bins from transspec.csv
ts = np.loadtxt(REC + "/fit_lcurves/transspec.csv", delimiter=",")
with open(OUT + "/bins_standard.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(
        [
            "order",
            "bin_index_in_order",
            "wave_centre_um",
            "wave_halfwidth_um",
            "wave_low_um",
            "wave_high_um",
            "lambda_over_dlambda",
        ]
    )
    for o in (2, 1):
        m = ts[:, 4] == o
        for i, r in enumerate(ts[m]):
            w.writerow(
                [
                    o,
                    i,
                    f"{r[0]:.9f}",
                    f"{r[1]:.9f}",
                    f"{r[0] - r[1]:.9f}",
                    f"{r[0] + r[1]:.9f}",
                    f"{r[0] / (2 * r[1]):.2f}",
                ]
            )
for o in (2, 1):
    m = ts[:, 4] == o
    t = ts[m]
    Rr = t[:, 0] / (2 * t[:, 1])
    add(
        "data",
        f"standard bins, order {o}",
        f"{m.sum()} bins; edges {t[0, 0] - t[0, 1]:.5f} to {t[-1, 0] + t[-1, 1]:.5f} um; "
        f"lambda/dlambda median {np.median(Rr):.1f} (min {Rr.min():.1f}, max {Rr.max():.1f})",
        "Reduction/fit_lcurves/transspec.csv",
        "all rows",
        "edges = centre -/+ half-width; every bin edge is in bins_standard.csv (computed from this file)",
    )

with open(OUT + "/settings_standard.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["stage", "key", "value", "file", "line", "note"])
    for r in rows:
        w.writerow([r["stage"], r["key"], r["value"], r["file"], r["line"], r["note"]])
print("settings rows", len(rows))

# ----------------------------------------------------------------------------- draft vs record
dr = yaml.safe_load(open(DRAFT))
lines_dr = yaml_keys_with_lines(DRAFT)


def norm(v):
    """Return `v` with the strings 'None' and 'null' turned into None, recursively."""
    if isinstance(v, str) and v.strip() in ("None", "null"):
        return None
    if isinstance(v, dict):
        return {k: norm(x) for k, x in v.items()}
    if isinstance(v, list):
        return [norm(x) for x in v]
    return v


def is_placeholder(v):
    """Return True if `v` is a $placeholder string."""
    return isinstance(v, str) and v.startswith("$")


out_rows = []
keys = list(std.keys()) + [k for k in dr if k not in std]
for k in keys:
    ls, ld = lines_std.get(k, ""), lines_dr.get(k, "")
    if k in std and k in dr:
        a_, b_ = norm(std[k]), norm(dr[k])
        if a_ == b_:
            out_rows.append([k, "same", fmt(std[k]), fmt(dr[k]), ls, ld, ""])
        elif isinstance(a_, dict) and isinstance(b_, dict) or (k.endswith("_kwargs")):
            # compare nested kwargs by sub-key
            subs = set(a_ if isinstance(a_, dict) else {}) | set(b_ if isinstance(b_, dict) else {})
            record_default_note = (
                "record is {} = exoTEDRF 2.0.0 defaults (not on disk); "
                "draft values below are explicit (2.5.0 step options)"
                if a_ == {}
                else ""
            )
            out_rows.append(
                [
                    k,
                    "different",
                    fmt(std[k]),
                    fmt(dr[k]),
                    ls,
                    ld,
                    record_default_note,
                ]
            )
            for s in sorted(a_ if False else (b_ if isinstance(b_, dict) else {})):
                bs = b_[s]
                as_ = a_.get(s) if isinstance(a_, dict) else None
                if isinstance(bs, dict):
                    for kk, vv in bs.items():
                        rv = (as_ or {}).get(kk, "<absent>")
                        out_rows.append(
                            [
                                f"{k}.{s}.{kk}",
                                "only in draft" if rv == "<absent>" else ("same" if rv == vv else "different"),
                                "" if rv == "<absent>" else fmt(rv),
                                fmt(vv),
                                "",
                                ld,
                                "sub-key; record side = 2.0.0 default, not on disk",
                            ]
                        )
        else:
            note = ""
            if is_placeholder(dr[k]):
                note = "draft value is a $placeholder filled per visit by the driver; record has a fixed value"
            out_rows.append([k, "different", fmt(std[k]), fmt(dr[k]), ls, ld, note])
    elif k in std:
        out_rows.append([k, "only in record", fmt(std[k]), "", ls, "", ""])
    else:
        out_rows.append([k, "only in draft", "", fmt(dr[k]), "", ld, ""])

# notes on keys that look like renames between exoTEDRF 2.0.0 and 2.5.0
# (read from the draft's own comments, not verified)
extra = {
    "SaturationStep": "draft has saturation_threshold (draft comment line 34: 2.0.0 ran the STScI SaturationStep)",
    "calculate_stability": "draft has PCAReconstructStep (draft line 60); "
    "record runs the PCA stability with 10 components, generate_lc True",
    "smoothing_scale": "not a key in the draft",
    "generate_order0_mask": "not a key in the draft (f277w exists in both)",
    "TracingStep": "not a key in the draft",
    "SourceTypeStep": "not a key in the draft",
    "Extract2DStep": "NIRSpec only",
    "WaveCorrStep": "NIRSpec only",
}
for r in out_rows:
    if r[0] in extra and not r[6]:
        r[6] = extra[r[0]]

# values in code, not yaml keys, that bear on the comparison
out_rows.append(
    [
        "code:CRDS_CONTEXT",
        "different",
        "jwst_1293.pmap (run_DMS.py line 23)",
        "(not a key; draft header comment says CRDS context 1290)",
        23,
        7,
        "record forces the context in code",
    ]
)
out_rows.append(
    [
        "code:versions",
        "different",
        "exotedrf 2.0.0, jwst 1.12.5 (environments/exotedrf.yml lines 76, 122)",
        "exotedrf 2.5.0 (draft line 1)",
        "",
        1,
        "keys marked only in draft are step options of the newer yaml; whether 2.0.0 accepts them is not checked",
    ]
)
with open(OUT + "/draft_vs_record.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["key", "status", "record_value", "draft_value", "record_line", "draft_line", "note"])
    w.writerows(out_rows)
from collections import Counter

print(Counter(r[1] for r in out_rows))
