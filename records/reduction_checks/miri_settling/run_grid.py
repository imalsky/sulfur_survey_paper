"""Grid of start-of-visit treatments (time cut x ramp on/off) on every MIRI visit: white light and every channel.
Orbit fixed at the production white-light values. Writes grid_<planet>.pkl."""
import pickle, sys
from multiprocessing import Pool
import numpy as np
from lib import VISITS, R1_WIDE, Fitter, fit_one, load, series, white_orbit_fit

CUT_MIN = [0, 2.4, 20, 40, 80, 120, 160]          # HAT-P-12b: 0, 6, 50, 100, 200, 300, 400 integrations
EXTRA_INTS = {"HD209458b": [2000, 6000, 8000, 12000]}
MIN_PRE_H = 0.4                                   # pre-ingress baseline kept after the cut
T14 = {"HAT-P-12b": 2.3376, "HD209458b": 3.072, "WASP-107b": 2.73864, "WASP-39b": 2.8032, "WASP-80b": 2.131}


def cuts_for(L):
    t = L["t"]; el = (t - t[0]) * 86400
    prod = [c for c in L["clip"] if c[0] == 0][0][1]
    n = {int(np.sum(el < m * 60)) for m in CUT_MIN} | {prod} | set(EXTRA_INTS.get(L["planet"], []))
    t1 = L["orb"]["t0"] - T14[L["planet"]] / 48
    return sorted(c for c in n if (t1 - t[c]) * 24 >= MIN_PRE_H), prod


def binned_early(t, r, w_min=10.0):
    """Residual means in 10-min bins from the first kept point; empirical bin scatter from bins after 1 h."""
    tb = (t - t[0]) * 1440
    k = (tb // w_min).astype(int)
    m = np.array([r[k == i].mean() for i in range(k.max() + 1) if np.any(k == i)])
    late = m[int(60 / w_min):]
    return m, float(np.std(late, ddof=1)) if len(late) > 3 else np.nan


def task(args):
    planet, cut, ramp = args
    L = load(planet)
    ch = [fit_one(L, c, cut, ramp) for c in range(len(L["wave"]))]
    for x in ch:
        x.pop("resid")
    F = Fitter(L, None, cut)
    w = F.ramp() if ramp else F.noramp()
    w["bins"], w["bin_sigma"] = binned_early(F.t, w.pop("resid"))
    w["t_first_h"] = float((F.t[0] - L["t"][0]) * 24)
    return planet, cut, ramp, ch, w


def characterise(planet):
    """Free-rate ramp on the white light from the first integration (and the mode's 144 s), r1 1-3000 per day."""
    L = load(planet)
    out = {}
    for cut in (0, int(np.sum((L["t"] - L["t"][0]) * 86400 < 144))):
        F = Fitter(L, None, cut)
        r = F.ramp(grid=R1_WIDE)
        nr = F.noramp()
        out[cut] = dict(r0=r["r0"], r1=r["r1"], chi2_ramp=r["chi2"], chi2_noramp=nr["chi2"], n=F.n,
                        bins_noramp=binned_early(F.t, nr["resid"]), bins_ramp=binned_early(F.t, r["resid"]))
    return planet, out


def orbit_bound(args):
    """White-light orbit refit (free t0, a/R*, inc) at one treatment, then the channels on that orbit."""
    planet, cut, ramp = args
    L = load(planet)
    r1 = None
    if ramp:
        r1 = Fitter(L, None, cut).ramp()["r1"]
    orb = white_orbit_fit(L, cut, ramp, r1)
    ch = [fit_one(L, c, cut, ramp, orbit=orb) for c in range(len(L["wave"]))]
    for x in ch:
        x.pop("resid")
    return planet, cut, ramp, orb, ch


if __name__ == "__main__":
    planets = sys.argv[1:] or VISITS
    tasks, meta = [], {}
    for p in planets:
        L = load(p)
        cuts, prod = cuts_for(L)
        meta[p] = dict(cuts=cuts, prod=prod, ramp_prod=L["ramp"], dt_s=L["dt_s"], wave=L["wave"],
                       depth_sci=L["depth_sci"], err_sci=L["err_sci"], t=L["t"], orb=L["orb"], clip=L["clip"])
        print(p, "cuts", cuts, "hours", [round(c * L["dt_s"] / 3600, 2) for c in cuts], "prod", prod, flush=True)
        tasks += [(p, c, r) for c in cuts for r in (False, True)]
    with Pool(4) as pool:
        res = pool.map(task, tasks, chunksize=1)
        ch = pool.map(characterise, planets)
        ob = []
        for p in planets:  # orbit bound: production and the two extreme cuts, production ramp setting
            c = meta[p]["cuts"]
            ob += [(p, x, meta[p]["ramp_prod"]) for x in sorted({c[0], meta[p]["prod"], c[-1]})] + [(p, c[-1], False)]
        obr = pool.map(orbit_bound, sorted(set(ob)))
    for p in planets:
        g = {(c, r): (chn, w) for (q, c, r, chn, w) in res if q == p}
        meta[p]["grid"] = g
        meta[p]["char"] = dict(ch)[p]
        meta[p]["orbit_bound"] = {(c, r): (o, chn) for (q, c, r, o, chn) in obr if q == p}
        pickle.dump(meta[p], open(f"grid_{p}.pkl", "wb"))
        print("wrote", p, flush=True)
