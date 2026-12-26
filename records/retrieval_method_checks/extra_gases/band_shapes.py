"""Which change to WASP-107b's free-gas model fills the MIRI bins it misses? One least-squares fit a job.

usage: python band_shapes.py FOLDER START COUNTS PROCESSES < jobs.jsonl   (petitRADTRANS python; 10 to 40 min a fit)
FOLDER holds a run's config.json and observations.npz (WASP-107b's with NRS2 added by add_nrs2.py). START is a JSON file
with the plain best fit. COUNTS is the visit's MIRI *_shared_err.csv, whose two count effects are taken off the MIRI
depths, as in simpler_models.py.
Each line of the jobs is a JSON object. All keys are optional:
  free       more free parameters, {name: start}: CS2; NAME@MIRI, MIRI's own value; NAME@2, a second limb's own
             value, with "share", the first limb's part of the depth; bands, bands:SO2 or bands:H2O, the temperature
             (K) of all or one gas's cross-sections while the scale height keeps the gas temperature; t_top and
             log_p_top, the temperature above a pressure (log10 bar); star:DETECTOR, the share of the star at star_t K;
             x:NAME and r:NAME, another cloud's mass share and grain radius in um (both log10), from the table NAME.npz;
             log_p_base and log_p_ceiling, the pressures (log10 bar) the mineral cloud lies between;
             band_um, band_width and band_log_k, a Gaussian cloud band's centre and sigma (um) and log10 peak (cm^2/g)
  start      other starting values, {name: value}
  fixed      parameters held, {name: value}
  without    detectors left out
  mass_free  true: the planet's mass (the scale height) has a wide prior, not its measured value
  star_t     temperature of the spots or bright regions, K
  miri_noise a CSV of simulated MIRI spectra, one a row, ppm: their covariance replaces MIRI's errors
Every detector but the first has a free offset, and NRS2 also a free slope.
"""

import csv
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

PAPER = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER / "code/so2_significance"))
import atmosphere
import gas_removal

EXTRA = ("CS2",)
STAR = PAPER.parent / "vulcan-retrieval/data/stellar/phoenix_bt_settl_m00.npz"
STAR_T, STAR_LOGG = 4425.0, 4.5  # WASP-107
FOLDER, START, COUNTS, PROCESSES = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4])
START = json.loads(START.read_text())
KEYS = {"SO2": "32S-16O2__", "H2O": "1H2-16O__"}  # the start of petitRADTRANS's name of each table

table_init = atmosphere.ChemistryTable.__init__


def init_with_extra(self, *a):
    """List the added gases too, so that their opacities are loaded."""
    table_init(self, *a)
    self.names = [*self.names, *EXTRA]


atmosphere.ChemistryTable.__init__ = init_with_extra
gas_removal.FREE_GASES += EXTRA


def priors(c):
    """Return the allowed range of every parameter."""
    return {
        "ln_r": c["prior_lnR0"],
        "mass": (1 - 3 * c["prior_lnM_sigma"], 1 + 3 * c["prior_lnM_sigma"]),
        "log_cloud": c["prior_log10kappa_cloud"],
        "cloud_slope": c["prior_cloud_alpha"],
        "log_so2": (-12, -2),
        **dict.fromkeys(gas_removal.FREE_GASES, (-12, -0.5)),
        "t": (300, 2200),
        "log_mie": c["prior_log10X_mie"],
        "log_r_mie": c["prior_log10r_mie"],
        "t_top": (300, 2500),
        "log_p_top": (-7.5, -2),
        "log_p_base": (-7, 1),
        "log_p_ceiling": (-8, 0),
        "share": (0.02, 0.98),
        "bands": (300, 2200),
        "band_um": (5.5, 11),
        "band_width": (0.05, 3),
        "band_log_k": (-7, 1),
    }


def star_ratio(o, t):
    """Return the flux of a star at ``t`` K over that of WASP-107, a mean over each bin."""
    with np.load(STAR) as d:
        flux = d["flux"][:, np.argmin(abs(d["logg"] - STAR_LOGG))]
        wl, nodes = d["wl_um"], d["teff_k"]
    at = [np.array([np.interp(x, nodes, f) for f in flux.T]) for x in (t, STAR_T)]
    a, b = [np.array([f[(wl >= lo) & (wl < hi)].mean() for lo, hi in zip(o["wl_lo"], o["wl_hi"])]) for f in at]
    return a / b


class HotBands:
    """Within the block, gases have the cross-sections of another temperature.

    The table nodes around the gas temperature ``t`` get the values of ``hot[gas]`` K.
    """

    def __init__(self, tables, t, hot):
        self.tables, self.t, self.hot, self.saved = tables, t, hot, []

    def __enter__(self):
        """Put the other cross-sections in."""
        for gas, t_hot in self.hot.items():
            name = next(k for k in self.tables["opacity_grid"] if k.startswith(KEYS[gas]))
            grid, n_p = self.tables["opacity_grid"][name], int(self.tables["pressure_grid_size"][name])
            nodes = np.asarray(self.tables["temperature_pressure_grid"][name])[::n_p, 0]
            i, f = atmosphere._cell(nodes, t_hot)
            values = (1 - f) * grid[..., i * n_p : (i + 1) * n_p] + f * grid[..., (i + 1) * n_p : (i + 2) * n_p]
            first = max(int(atmosphere._cell(nodes, self.t)[0]) - 1, 0)
            last = min(first + 4, len(nodes))
            span = slice(first * n_p, last * n_p)
            self.saved.append((grid, span, grid[..., span].copy()))
            grid[..., span] = np.concatenate([values] * (last - first), -1)

    def __exit__(self, *_):
        """Put the saved ones back."""
        while self.saved:
            grid, span, old = self.saved.pop()
            grid[..., span] = old


class Fit:
    """One job: the data it uses, its free parameters and its model."""

    def __init__(self, job):
        self.job = job
        self.free = {k: v for k, v in (START | job.get("free", {})).items() if k not in job.get("fixed", {})}
        other = {"bands": (300, 2000), "star:": (-0.3, 0.3)}
        limits = {k: PRIOR.get(k.split("@")[0], other.get(k[:5])) for k in self.free}
        for k in limits:
            if k[:2] in {"x:", "r:"}:
                limits[k] = PRIOR["log_mie" if k[0] == "x" else "log_r_mie"]
        if job.get("mass_free"):
            limits["mass"] = (0.5, 4)
        self.lo, self.hi = np.array(list(limits.values()), float).T
        cov = COV.copy()
        if "miri_noise" in job:
            d = np.loadtxt(job["miri_noise"], delimiter=",") * 1e-6
            n, k = d.shape
            cov[np.ix_(MIRI, MIRI)] = np.cov(d.T) * (n - 1) / (n - k - 2)  # Hartlap et al. 2007
        self.errors = cov.copy()
        out = np.isin(GROUP, job.get("without", []))
        cov[out] = cov[:, out] = 0
        cov[out, out] = 1.0  # depths are of order 0.01, so such a bin has no weight
        self.white = np.linalg.inv(np.linalg.cholesky(cov))
        nrs2 = GROUP == "NRS2"
        nuisance = [(GROUP == g).astype(float) for g in DETECTORS[1:]]
        if nrs2.any():
            nuisance.append(nrs2 * (O["wl"] - O["wl"][nrs2].mean()))
        self.nuisance = np.array(nuisance).T
        self.basis = np.linalg.qr(self.white @ self.nuisance)[0]
        self.star = star_ratio(O, job["star_t"]) if "star_t" in job else None

    def full(self, x):
        """Return every parameter for the scaled free ones."""
        free = dict(zip(self.free, self.lo + (self.hi - self.lo) * x))
        return dict.fromkeys(EXTRA, -30.0) | self.job.get("fixed", {}) | free

    def depth(self, p):
        """Return the binned depths of one or two limbs, or None where the model fails."""
        second = {k[:-2]: v for k, v in p.items() if k.endswith("@2")}
        one = {k: v for k, v in p.items() if not k.endswith("@2")}
        share = one.pop("share", 0.5)
        a = self.limb(one)
        if not second:
            return a
        b = self.limb(one | second)
        return None if a is None or b is None else share * a + (1 - share) * b

    def limb(self, p):
        """Return the depths of one limb, with MIRI's own values in MIRI's bins."""
        own = {k[:-5]: v for k, v in p.items() if k.endswith("@MIRI")}
        shared = {k: v for k, v in p.items() if not k.endswith("@MIRI")}
        d = self.column(shared)
        if not own or d is None:
            return d
        e = self.column(shared | own)
        return None if e is None else np.where(MIRI, e, d)

    def column(self, p):
        """Return the depths of one column of gas."""
        p = dict(p)
        t_top, log_p_top = p.pop("t_top", None), p.pop("log_p_top", None)
        base, ceiling = p.pop("log_p_base", 9), p.pop("log_p_ceiling", -99)
        log_p = np.log10(MODEL.p_bar)
        LAYER[:] = 1 / (1 + np.exp((log_p - base) / 0.05)) / (1 + np.exp((ceiling - log_p) / 0.05))
        hot = {k[6:]: p.pop(k) for k in list(p) if k.startswith("bands:")}
        bands = p.pop("bands", None)
        if bands is not None:  # every cross-section at this temperature, the scale height as before
            p |= {"mass": p["mass"] * bands / p["t"], "t": bands}
        star = {k[5:]: p.pop(k) for k in list(p) if k.startswith("star:")}
        band = [p.pop(k, None) for k in ("band_um", "band_width", "band_log_k")]
        clouds = {k[2:]: (p.pop(k), p.pop(f"r:{k[2:]}")) for k in list(p) if k.startswith("x:")}

        def layers(vmr, t):
            q = PLAIN_LAYERS(vmr, t)
            if q is None or t_top is None:
                return q
            above = 1 / (1 + np.exp((np.log10(MODEL.p_bar) - log_p_top) / 0.15))
            return t + (t_top - t) * above, q[1], q[2]

        def condensates(log_r):
            k = PLAIN_MIE(log_r)
            for name, (amount, log_r2) in clouds.items():
                k = k + 10 ** (amount - p["log_mie"]) * mineral(name, log_r2)
            if band[0] is not None:
                k = k + 10 ** (band[2] - p["log_mie"]) * np.exp(-0.5 * ((WL - band[0]) / band[1]) ** 2)
            return k

        MODEL.free_atmosphere, MODEL._mie_opacity = layers, condensates
        with HotBands(MODEL.rt._lines_loaded_opacities, p["t"], hot):
            d = CASE.depth(p)
        if d is not None:
            for detector, share in star.items():
                d = np.where(GROUP == detector, d / (1 - share * (1 - self.star)), d)
        return d

    def run(self):
        """Fit, and return the chi-squares, the parameters, the offsets and MIRI's residuals."""

        def residual(x):
            p = self.full(x)
            d = self.depth(p)
            if d is None:
                return np.full(len(Y) + 1, 1e3)
            r = self.white @ (Y - d)
            mass = 0 if self.job.get("mass_free") else (p["mass"] - 1) / CASE.config["prior_lnM_sigma"]
            return np.append(r - self.basis @ (self.basis.T @ r), mass)

        start = np.array([self.job.get("start", {}).get(k, v) for k, v in self.free.items()])
        x0 = np.clip((start - self.lo) / (self.hi - self.lo), 1e-3, 1 - 1e-3)
        r = least_squares(residual, x0, bounds=(0, 1), diff_step=2e-3, x_scale=0.1, max_nfev=60)
        p = self.full(r.x)
        d = self.depth(p)
        z = np.linalg.lstsq(self.white @ self.nuisance, self.white @ (Y - d), rcond=None)[0]
        e = Y - d - self.nuisance @ z
        chi = {}
        for g in DETECTORS:
            k = GROUP == g
            chi[g] = round(float(e[k] @ np.linalg.solve(self.errors[np.ix_(k, k)], e[k])), 1)
        return 2 * r.cost, chi, {k: round(float(p[k]), 2) for k in p}, (z * 1e6).round(), (e[MIRI] * 1e6).round()


def mineral(name, log_r):
    """Return the opacity of another condensate on the model's wavelengths, cm^2 per gram of it."""
    with np.load(MINERALS / f"{name}.npz") as d:
        nodes = d["log10_r_um"]
        i, f = atmosphere._cell(nodes, log_r)
        a, b = [np.interp(WL, d["wl_um"], np.log(d["kappa"][j])) for j in (i, i + 1)]
    return np.exp((1 - f) * a + f * b)


def cloud_in_layer(additional_absorption_opacities_function=None, **k):
    """Return petitRADTRANS's transit radii with the mineral cloud's opacity kept to its layer."""
    f = additional_absorption_opacities_function
    return PLAIN_RADII(additional_absorption_opacities_function=f and (lambda w, p: f(w, p) * LAYER), **k)


def run(job):
    """Run one job in a worker."""
    return job, *Fit(job).run()


MINERALS = Path("/scratch/imalsky/unknowns/aerosol")
CASE = gas_removal.Case(FOLDER, "free")
MODEL = CASE.model
WL = 2.99792458e14 / MODEL.rt.frequencies  # um
PLAIN_LAYERS, PLAIN_MIE = MODEL.free_atmosphere, MODEL._mie_opacity
PLAIN_RADII, LAYER = MODEL.rt.calculate_transit_radii, np.ones(MODEL.p_bar.size)
MODEL.rt.calculate_transit_radii = cloud_in_layer
PRIOR = priors(CASE.config)
with np.load(FOLDER / "observations.npz") as f:
    O = dict(f)
Y, GROUP = O["depth"], O["group"].astype(str)
COV = O["sigma"][:, None] * O["correlation"] * O["sigma"]
MIRI = GROUP == "MIRI"
with COUNTS.open() as f:
    _rows = list(csv.DictReader(f))
_table = {k: np.array([float(r[k]) for r in _rows]) for k in _rows[0] if k}
for _name, _error in (("rp/rs_after_reset", 0.3), ("rp/rs_count_rate", 0.4)):  # the effect and its relative error
    _d = np.where(MIRI, np.interp(O["wl"], _table["wave"], _table[_name] * 2 * _table["rp/rs"]), 0)
    Y = Y + _d
    COV = COV + _error**2 * np.outer(_d, _d)
DETECTORS = [CASE.config["offset_reference"], *(str(g) for g in dict.fromkeys(GROUP))]
DETECTORS = list(dict.fromkeys(DETECTORS))  # the reference first

if __name__ == "__main__":
    t = time.time()
    jobs = [json.loads(x) for x in sys.stdin if x.strip()]
    print("MIRI um", *O["wl"][MIRI].round(2), flush=True)
    with Pool(PROCESSES) as pool:
        for job, chi2, chi, p, z, e in pool.imap_unordered(run, jobs):
            print(f"{json.dumps(job)}: chi2 {chi2:.1f} {chi} {p}", "offsets", *z, "MIRI ppm", *e, flush=True)
    print(f"{(time.time() - t) / 60:.0f} min")
