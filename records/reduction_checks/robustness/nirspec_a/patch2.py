import pathlib

p = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a/run_visit.py")
s = p.read_text()


def rep(a, b):
    global s
    if a not in s:
        raise KeyError(a[:70])
    s = s.replace(a, b)


rep('                 n_used_min=int(r["n"].min()))',
    '                 n_used_min=int(r["n"].min()), n_ld_bound=r["n_ld_bound"])')
rep('''CLIP_VARIANTS = [''', '''# Literature orbits fixed from one paper's fit (a/R*, impact parameter or inclination), where the paper is on disk:
# Carter et al. 2024 posteriors (WASP-39b, Zenodo 10161743), Gressier et al. 2025 table (HAT-P-26b: a/R* 12.52, b 0.481),
# Mayo et al. 2025 (WASP-166b, as coded in depth_offsets/soss_g395/rungs2.py), Heinke et al. 2026 (HAT-P-12b SOSS visit,
# as coded there: a/R* 11.69, b 0.258). TOI-1130b and WASP-96b: no paper orbit on disk; catalogue only.
LITERATURE = {
    "WASP-39b": ("Carter et al. 2024", 11.3904973685, float(np.degrees(np.arccos(0.4497905049 / 11.3904973685)))),
    "HAT-P-26b": ("Gressier et al. 2025", 12.52, float(np.degrees(np.arccos(0.481 / 12.52)))),
    "WASP-166b": ("Mayo et al. 2025", 11.067521144230552, 87.77690843085097),
    "HAT-P-12b": ("Heinke et al. 2026 (SOSS visit)", 11.69, float(np.degrees(np.arccos(0.258 / 11.69)))),
}
CLIP_VARIANTS = [''')
# paper-stated start trim and systematics
rep('''        go("base_linear_ramp", "baseline", d, ramp=True)''',
    '''        go("base_linear_ramp", "baseline", d, ramp=True)
        if planet == "WASP-166b":  # Mayo et al. 2025: c0, c1 plus centroid decorrelation (no x position on disk)
            go("base_stated_linear_ypos_ywidth", "baseline_stated", d, regs=[v["cy"], v["csy"]])
        if planet == "HAT-P-26b":  # Gressier et al. 2025 remove the first 15 integrations for a settling ramp
            tt = v["time"]
            go("trim_start_paper_15ints", "trim_paper", d, trim_start_s=float(0.5 * (tt[14] + tt[15] - 2 * tt[0]) * 86400))''')
rep('''        wl = L.fit_white([v], fixed_aj=(lit["a"], lit["inc"]))
        orb = dict(t0=wl["t0"], per=v["orbit"]["per"], a=lit["a"], inc=lit["inc"])
        r = L.fit_all(v, orbit=orb, steps=v["step_times"])
        record(d, "orb_literature", "orbit", r,
               f"a {lit['a']} inc {lit['inc']} (catalogue); t0 refit {wl['t0']-v['orbit']['t0']:+.5f} d",
               extra=dict(dchi2_white=(wl["chi2"] - wown["chi2"]) / wown["chi2red"], white_chi2red_own=wown["chi2red"]))''',
    '''        sets = [("orb_catalogue", "pscomppars", lit["a"], lit["inc"])]
        if planet in LITERATURE:
            ref, la, li = LITERATURE[planet]
            sets.append(("orb_literature", ref, la, li))
        for nm, ref, la, li in sets:
            wl = L.fit_white([v], fixed_aj=(la, li))
            orb = dict(t0=wl["t0"], per=v["orbit"]["per"], a=la, inc=li)
            r = L.fit_all(v, orbit=orb, steps=v["step_times"])
            record(d, nm, "orbit", r, f"{ref}: a {la:.4f} inc {li:.3f}; t0 refit {wl['t0']-v['orbit']['t0']:+.5f} d",
                   extra=dict(dchi2_white=(wl["chi2"] - wown["chi2"]) / wown["chi2red"], white_chi2red_own=wown["chi2red"]))''')
p.write_text(s)
print("ok")
