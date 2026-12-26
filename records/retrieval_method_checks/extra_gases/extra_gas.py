"""Free-gas best fits of a MIRI planet with more gases: which one fills the bins the survey's model misses?

usage: python extra_gas.py CASE PROCESSES {all,pair,others}   (petitRADTRANS python; 5 to 20 min a fit)
"all" adds each gas of MORE alone, from two starts, then all of them. "pair" adds CS2, CS and both; on WASP-107b and
WASP-80b also with the bins of one band left out (their errors made infinite). "others" adds each gas of OTHERS alone
and beside CS2, moves MIRI's wavelengths by a fixed amount, and on those two planets leaves the bands out for H2O2 too.
The model is the free-gas one of simpler_models.py with the mineral cloud, and starts at its best fit. Chi-squares by
detector always hold every bin.
"""

import ast, os, re, shutil, sys, time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

PAPER = Path(__file__).resolve().parents[3]
EVEN = PAPER / "records/reduction_checks/miri_count_rate/even_shift"
sys.path[:0] = [str(EVEN), str(PAPER / "code/so2_significance")]
import atmosphere, gas_removal

MORE = ("CS2", "H2CO", "SO", "CS", "SH", "OCS", "C2H2")
OTHERS = {  # the survey's other tables with bands in MIRI's range, by petitRADTRANS's name for the file
    "N2O": "14N2-16O",
    "H2O2": "1H2-16O2",
    "NO": "14N-16O",
    "C2H4": "12C2-1H4",
    "CH3": "12C-1H3",
}
SHIFTS = (-0.12, -0.08, -0.04, 0.04, 0.08, 0.12, 0.16, 0.20)  # um, added to MIRI's wavelengths
BANDS = {"nothing": (0, 0), "4.4-4.8": (4.4, 4.8), "6.5-6.75": (6.5, 6.75), "7.5-8.0": (7.5, 8.0)}  # um
KIND = (False, True, False)  # free gases, mineral cloud, no patches
CASE, PROCESSES, MODE = sys.argv[1], int(sys.argv[2]), sys.argv[3]

if MODE == "others":
    MORE = ("CS2", *OTHERS)
    old, new = atmosphere.DATA, Path("/scratch/imalsky/unknowns/prt_others")  # petitRADTRANS wants one tree of files
    gases = "opacity_input/opacities/lines/correlated_k"
    if not new.exists():
        shutil.copytree(old, new, copy_function=os.symlink)
        for gas, name in OTHERS.items():
            (new / gases / gas / name).mkdir(parents=True)
            file = new / gases / gas / name / f"{name}__ExoMolOP.R1000_0.3-50mu.ktable.petitRADTRANS.h5"
            file.symlink_to(PAPER.parent / f"vulcan-retrieval/data/exomolop/{gas}.ktable.h5")
    atmosphere.DATA = new

table_init = atmosphere.ChemistryTable.__init__


def init_with_more(self, *a):
    """Read the chemistry table and list the added gases too, so that their opacities are loaded."""
    table_init(self, *a)
    self.names = [*self.names, *(g for g in MORE if g not in self.names)]


atmosphere.ChemistryTable.__init__ = init_with_more
gas_removal.FREE_GASES += MORE
sys.argv = ["", CASE, "0"]
import simpler_models as sm

start = f"{CASE} free gases  mineral 1 MIRI offset free"
line = next(x for x in open(EVEN / "simpler_models.log") if x.startswith(start))
BEST = ast.literal_eval(re.findall(r"\{[^{}]*\}", line)[-1])
PRIOR = sm.names(KIND)
miri = sm.g == "MIRI"


def fit(a):
    """Least squares over the gases' amounts and the rest, with the detectors' offsets solved exactly."""
    extra, first, band, shift = a
    sm.cases[False].model.bin_weights = WEIGHTS[shift]
    out = (sm.o["wl"] > BANDS[band][0]) & (sm.o["wl"] < BANDS[band][1])
    cov = sm.C.copy()
    cov[out] = cov[:, out] = 0
    cov[out, out] = 1.0  # depths are of order 0.01, so such a bin has no weight
    white = np.linalg.inv(np.linalg.cholesky(cov))
    names = [*BEST, *extra]
    lo, hi = np.array([PRIOR[x] for x in names], float).T
    offsets = np.array([sm.g == q for q in sm.gr_names if q != sm.ref], float)
    basis = np.linalg.qr(white @ offsets.T)[0]

    def full(x):
        return dict.fromkeys(MORE, -30.0) | dict(zip(names, lo + (hi - lo) * x))

    def residual(x):
        p = full(x)
        d = sm.depth(p, KIND)
        if d is None:
            return np.full(len(sm.y) + 1, 1e3)
        r = white @ (sm.y - d)
        return np.append(r - basis @ (basis.T @ r), (p["mass"] - 1) / sm.cfg["prior_lnM_sigma"])

    x0 = np.clip((np.array([BEST.get(q, first) for q in names]) - lo) / (hi - lo), 1e-3, 1 - 1e-3)
    r = least_squares(residual, x0, bounds=(0, 1), diff_step=2e-3, x_scale=0.1, max_nfev=50)
    p = full(r.x)
    d = sm.depth(p, KIND)
    z = np.linalg.lstsq(white @ offsets.T, white @ (sm.y - d), rcond=None)[0]
    e = sm.y - d - offsets.T @ z
    chi = {}
    for q in sm.gr_names:
        k = sm.g == q
        chi[str(q)] = round(float(e[k] @ np.linalg.solve(sm.C[np.ix_(k, k)], e[k])), 1)
    return a, 2 * r.cost, chi, p, e[miri] / sm.s[miri]


if __name__ == "__main__":
    t = time.time()
    sm.cases[False] = gas_removal.Case(sm.folder, "free")
    model = sm.cases[False].model
    wl = 2.99792458e14 / model.rt.frequencies  # um
    WEIGHTS = {0: model.bin_weights}
    if MODE == "all":
        jobs = [((), -6, "nothing"), *(((g,), v, "nothing") for g in MORE for v in (-4.5, -7)), (MORE, -6, "nothing")]
    elif MODE == "pair":
        bands = BANDS if CASE in ("wasp107b", "wasp80b") else ("nothing",)
        jobs = [(g, -4.5, b) for g in ((), ("CS2",), ("CS",), ("CS2", "CS")) for b in bands]
    else:
        WEIGHTS |= {v: atmosphere._bin_weights(wl, sm.o["wl_lo"] + v * miri, sm.o["wl_hi"] + v * miri) for v in SHIFTS}
        jobs = [(g, -5, "nothing") for g in ((), ("CS2",), *((q,) for q in OTHERS), *(("CS2", q) for q in OTHERS))]
        jobs += [(g, -5, "nothing", v) for g in ((), ("CS2",)) for v in SHIFTS]
        if CASE in ("wasp107b", "wasp80b"):
            jobs += [(g, -5, b) for g in (("H2O2",), ("CS2", "H2O2")) for b in [*BANDS][1:]]
    jobs = [(*j, 0)[:4] for j in jobs]
    print("um", *sm.o["wl"][miri].round(2), flush=True)
    with Pool(PROCESSES) as pool:
        for (extra, first, band, shift), chi2, chi, p, e in pool.imap_unordered(fit, jobs):
            amounts = {g: round(float(p[g]), 2) for g in (*extra, "CH4", "log_so2", "t")}
            moved = f", MIRI moved {shift} um" if shift else ""
            print(f"{CASE} + {','.join(extra) or 'nothing'} from {first}, without {band}{moved}:", end=" ")
            print(f"chi2 {chi2:.1f} {chi} {amounts} MIRI residual/error", *e.round(1), flush=True)
    print(f"{(time.time() - t) / 60:.0f} min")
