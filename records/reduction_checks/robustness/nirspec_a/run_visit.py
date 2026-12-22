"""All alternatives for one planet (its NRS1/NRS2 or G395M detector); writes perbin/ and metrics/ CSVs.

usage: run_visit.py PLANET
Every alternative is a least-squares refit of the Stage 4 science light curves; the change is against the
least-squares refit with production settings (which reproduces the production depths to ~1 ppm).
"""
import json
import os
import sys
import tomllib

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a")
import rlib as L
from chk_ld import ld_table

HERE = L.HERE
TOML = L.PAPER / "code/reduction_pipeline/targets.toml"
DETS = {"WASP-39b": ["nrs1", "nrs2"], "HAT-P-26b": ["nrs1", "nrs2"], "TOI-1130b": ["nrs1", "nrs2"],
        "WASP-96b": ["nrs1", "nrs2"], "HAT-P-12b": ["nrs1"], "WASP-166b": ["nrs1"]}
# Literature orbits fixed from one paper's fit (a/R*, impact parameter or inclination), where the paper is on disk:
# Carter et al. 2024 posteriors (WASP-39b, Zenodo 10161743), Gressier et al. 2025 table (HAT-P-26b: a/R* 12.52, b 0.481),
# Mayo et al. 2025 (WASP-166b, as coded in depth_offsets/soss_g395/rungs2.py), Heinke et al. 2026 (HAT-P-12b SOSS visit,
# as coded there: a/R* 11.69, b 0.258). TOI-1130b and WASP-96b: no paper orbit on disk; catalogue only.
LITERATURE = {
    "WASP-39b": ("Carter et al. 2024", 11.3904973685, float(np.degrees(np.arccos(0.4497905049 / 11.3904973685)))),
    "HAT-P-26b": ("Gressier et al. 2025", 12.52, float(np.degrees(np.arccos(0.481 / 12.52)))),
    "WASP-166b": ("Mayo et al. 2025", 11.067521144230552, 87.77690843085097),
    "HAT-P-12b": ("Heinke et al. 2026 (SOSS visit)", 11.69, float(np.degrees(np.arccos(0.258 / 11.69)))),
}
CLIP_VARIANTS = ["sig3", "sig4", "sig7", "noclip", "box20", "unbin", "std", "oldS3"]


def with_lc(v, d):
    lc = dict(v)
    for k in ("time", "flux", "err", "mask"):
        lc[k] = d[k]
    return lc


def main(planet):
    cfg = tomllib.loads(TOML.read_text())[planet]
    lit = dict(a=float(cfg["a_rs"]), inc=float(cfg["inc"]))
    vs = {d: L.load_visit(planet, d) for d in DETS[planet]}
    rows, perbin = {d: [] for d in vs}, {d: [] for d in vs}
    base, ldtab = {}, {}
    for d, v in vs.items():
        base[d] = L.fit_all(v, steps=v["step_times"])
        ldtab[d] = ld_table(planet, d, v)

    def record(d, name, group, r, note="", extra=None):
        v = vs[d]
        delta = (r["depth"] - base[d]["depth"]) * 1e6
        err_ratio = r["err"] / base[d]["err"]
        m = L.shape_metrics(v["wave"], delta, v["prod_err"] * 1e6, err_ratio)
        m.update(alternative=name, group=group, note=note, planet=planet, det=d,
                 err_ratio_p16=float(np.nanpercentile(err_ratio, 16)), err_ratio_p84=float(np.nanpercentile(err_ratio, 84)),
                 n_used_min=int(r["n"].min()), n_ld_bound=r["n_ld_bound"])
        if base[d]["n"].tolist() == r["n"].tolist():
            s2 = base[d]["chi2"] / base[d]["n"]
            m["dchi2_total"] = float(np.sum((r["chi2"] - base[d]["chi2"]) / s2))  # + : alternative fits worse
            m["dchi2_per_channel"] = m["dchi2_total"] / len(r["n"])
        else:
            m["dchi2_total"] = m["dchi2_per_channel"] = np.nan
        m.update(extra or {})
        rows[d].append(m)
        perbin[d].append(pd.DataFrame(dict(wavelength_um=v["wave"], delta_ppm=delta, err_ppm=v["prod_err"] * 1e6,
                                           err_alt_ppm=r["err"] * 1e6, alternative=name)))

    def go(name, group, d, **kw):
        v = vs[d]
        st = kw.pop("steps", v["step_times"])
        r = L.fit_all(v, steps=st, **kw)
        record(d, name, group, r, kw.pop("note", ""))
        return r

    for d, v in vs.items():
        # (1) limb darkening
        pr = v["ld"]
        t = ldtab[d]
        for name, var in [("ld_stagger", "stagger"), ("ld_kurucz_tri", "kurucz_tri"), ("ld_kurucz_nearest", "kurucz"),
                          ("ld_mps2_tri", "mps2_tri"), ("ld_mps1_nearest", "mps1")]:
            u = pr + (t[var] - t["mps1_tri"])
            go(name, "ld_grid", d, lds=u)
        go("ld_prior0.1", "ld_free", d, ld_mode="prior", ld_sigma=0.1)
        go("ld_free01", "ld_free", d, ld_mode="free")
        # (3) baseline
        go("base_quadratic", "baseline", d, quad=True)
        go("base_flat", "baseline", d, flat=True)
        go("base_linear_ramp", "baseline", d, ramp=True)
        if planet == "WASP-166b":  # Mayo et al. 2025: c0, c1 plus centroid decorrelation (no x position on disk)
            go("base_stated_linear_ypos_ywidth", "baseline_stated", d, regs=[v["cy"], v["csy"]])
        if planet == "HAT-P-26b":  # Gressier et al. 2025 remove the first 15 integrations for a settling ramp
            tt = v["time"]
            go("trim_start_paper_15ints", "trim_paper", d, trim_start_s=float(0.5 * (tt[14] + tt[15] - 2 * tt[0]) * 86400))
        # (4) trim
        for s in (900, 1800, 3600):
            go(f"trim_start_{s}s", "trim", d, trim_start_s=float(s))
        go("trim_end_1800s", "trim", d, trim_end_s=1800.0)
        # (5) clipping and (6) extraction / earlier Stage 3 products on disk
        for var in CLIP_VARIANTS:
            f = HERE / "lc" / f"{planet}_{d}_{var}.h5"
            if not f.exists():
                print("missing", f, flush=True)
                continue
            dd = L.read_lc(str(f))
            if dd["flux"].shape != v["flux"].shape:
                print("shape mismatch", f, flush=True)
                continue
            r = L.fit_all(v, lc=with_lc(v, dd), steps=v["step_times"])
            record(d, f"clip_{var}" if var.startswith(("sig", "noclip", "box", "unbin")) else f"s3_{var}",
                   "clip" if var.startswith(("sig", "noclip", "box", "unbin")) else "extraction", r)
        print(planet, d, "LD/baseline/trim/clip done", flush=True)

    # (2) orbit: own white-light least-squares fit, literature a/R* and inclination (t0 refit), joint white light
    for d, v in vs.items():
        w = L.fit_white([v])
        orb = dict(t0=w["t0"], per=v["orbit"]["per"], a=w["a"], inc=w["inc"])
        r = L.fit_all(v, orbit=orb, steps=v["step_times"])
        wown = w
        record(d, "orb_own_lsq_white", "orbit", r,
               f"white LSQ t0 {w['t0']-v['orbit']['t0']:+.5f} d a {w['a']:.3f} (prod {v['orbit']['a']:.3f}) inc {w['inc']:.3f} (prod {v['orbit']['inc']:.3f})")
        sets = [("orb_catalogue", "pscomppars", lit["a"], lit["inc"])]
        if planet in LITERATURE:
            ref, la, li = LITERATURE[planet]
            sets.append(("orb_literature", ref, la, li))
        for nm, ref, la, li in sets:
            wl = L.fit_white([v], fixed_aj=(la, li))
            orb = dict(t0=wl["t0"], per=v["orbit"]["per"], a=la, inc=li)
            r = L.fit_all(v, orbit=orb, steps=v["step_times"])
            record(d, nm, "orbit", r, f"{ref}: a {la:.4f} inc {li:.3f}; t0 refit {wl['t0']-v['orbit']['t0']:+.5f} d",
                   extra=dict(dchi2_white=(wl["chi2"] - wown["chi2"]) / wown["chi2red"], white_chi2red_own=wown["chi2red"]))
    if len(vs) == 2:
        w = L.fit_white(list(vs.values()))
        for d, v in vs.items():
            orb = dict(t0=w["t0"], per=v["orbit"]["per"], a=w["a"], inc=w["inc"])
            r = L.fit_all(v, orbit=orb, steps=v["step_times"])
            record(d, "orb_joint_nrs1_nrs2", "orbit", r,
                   f"joint t0 {w['t0']-v['orbit']['t0']:+.5f} d a {w['a']:.3f}+-{w['a_err']:.3f} inc {w['inc']:.3f}+-{w['inc_err']:.3f}")
    # orbit +-1 sigma of a/R* (production white-light posterior width), inclination and t0 refit in white light
    for d, v in vs.items():
        oj = json.loads((L.PROD / planet / "orbit.json").read_text())["detectors"][d]["estimates"]["a"]
        sig = 0.5 * (oj["err_lo"] + oj["err_hi"])
        for sgn, nm in ((+1, "plus"), (-1, "minus")):
            a = v["orbit"]["a"] + sgn * sig
            res = L.fit_white([v], fixed_a=a)
            orb = dict(t0=res["t0"], per=v["orbit"]["per"], a=a, inc=res["inc"])
            r = L.fit_all(v, orbit=orb, steps=v["step_times"])
            record(d, f"orb_a_{nm}1sig", "orbit", r, f"a {a:.3f} (sigma {sig:.3f}) inc {res['inc']:.3f} refit")

    out = HERE / "results"
    (out / "perbin").mkdir(parents=True, exist_ok=True)
    for d in vs:
        pd.DataFrame(rows[d]).to_csv(out / f"metrics_{planet}_{d}.csv", index=False)
        pd.concat(perbin[d]).to_csv(out / "perbin" / f"{planet}_{d}_perbin.csv", index=False)
        pd.DataFrame(dict(wavelength_um=vs[d]["wave"], base_lsq_depth_ppm=base[d]["depth"] * 1e6,
                          prod_depth_ppm=vs[d]["prod_depth"] * 1e6, err_ppm=vs[d]["prod_err"] * 1e6,
                          base_lsq_err_ppm=base[d]["err"] * 1e6)).to_csv(out / f"base_{planet}_{d}.csv", index=False)
    print(planet, "finished", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
