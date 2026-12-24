"""Rungs on the current products: our orbit/LD vs the paper's orbit (and LD where its recovered coefficients are on disk).
Paper orbits: from the depth_offsets logs (recovered from the record's own models)."""
import sys, numpy as np
import lib as L
S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/depth_offsets/"
def carter(t0):
    P, A, B, T0 = 4.0552842518, 11.3904973685, 0.4497905049, 2459791.6120684328 - 2400000.5
    n = np.round((t0 - T0) / P); return dict(t0=T0 + n * P, per=P, a=A, inc=L.inc_from_b(A, B))
CASES = {
 ("WASP-15b","nrs1"): (dict(t0=60336.166397745656, per=3.7520997, a=7.526265099437817, inc=86.13729456096713), S+"wasp15b/nrs1_their_ld.csv"),
 ("WASP-15b","nrs2"): (dict(t0=60336.166484176654, per=3.7520997, a=7.545291555281626, inc=86.21717256981422), S+"wasp15b/nrs2_their_ld.csv"),
 ("HAT-P-30b","nrs1"): (dict(t0=60380.139372, a=6.8171, inc=82.7428), S+"hatp30b/HAT-P-30b_nrs1_their_ld.csv"),
 ("HAT-P-30b","nrs2"): (dict(t0=60380.139345, a=6.7989, inc=82.7175), S+"hatp30b/HAT-P-30b_nrs2_their_ld.csv"),
 ("NGTS-2b","nrs1"): (dict(t0=60501.389230, per=4.5111230, a=7.709, inc=87.276), None),
 ("NGTS-2b","nrs2"): (dict(t0=60501.389230, per=4.5111230, a=7.709, inc=87.276), None),
 ("WASP-39b","nrs1"): ("carter", None), ("WASP-39b","nrs2"): ("carter", None),
 ("HAT-P-1b","nrs1"): (dict(a=9.975, inc=85.728), None), ("HAT-P-1b","nrs2"): (dict(a=9.975, inc=85.728), None),
 ("HAT-P-26b","nrs1"): (dict(a=12.52, inc=87.799), None), ("HAT-P-26b","nrs2"): (dict(a=12.52, inc=87.799), None),
 ("WASP-166b","nrs1"): (dict(a=11.57, inc=88.40), None),
 ("WASP-96b","nrs1"): (dict(a=8.989022994, inc=85.34301656), None), ("WASP-96b","nrs2"): (dict(a=8.989022994, inc=85.34301656), None),
 ("HAT-P-12b","nrs1"): (dict(a=11.72, inc=88.9), None),
}
FREE = len(sys.argv) > 1 and "--free" in sys.argv
for arg in [x for x in sys.argv[1:] if not x.startswith('--')]:
    target, det = arg.split(":")
    v = L.our_visit(target, det); orb, ldf = CASES[(target, det)]
    if orb == "carter": orb = carter(v["orbit"]["t0"])
    orb = dict(v["orbit"], **orb)
    a = (v["time"], v["flux"], v["err"], v["mask"]); kw = dict(steps=v["steps"], ramp=False)
    eo, ep, dp = v["e_ours"], v["e_pub"], v["d_pub"]
    rows = {"1 ours: our (shared) orbit, our MPS LD": L.fit_all(*a, v["orbit"], v["ld"], **kw)[0],
            "2 ours: paper orbit, our LD": L.fit_all(*a, orb, v["ld"], **kw)[0]}
    if ldf:
        ld = np.loadtxt(ldf, delimiter=",", comments="#")
        rows["3 ours: our orbit, paper LD"] = L.fit_all(*a, v["orbit"], ld, **kw)[0]
        rows["4 ours: paper orbit, paper LD"] = L.fit_all(*a, orb, ld, **kw)[0]
    if FREE:
        o = L.fit_all(*a, v["orbit"], None, **kw); rows["5 ours: our orbit, u1,u2 free in [0,1]"] = o[0]; efree = o[1]
        o2 = L.fit_all(*a, v["orbit"], v["ld"], **kw); efix = o2[1]
        rows["6 ours: paper orbit, u1,u2 free in [0,1]"] = L.fit_all(*a, orb, None, **kw)[0]
        print(f"  [LS error ratio, free-LD / fixed-LD fit of ours: median {np.median(efree/efix):.3f}; ours-fixed/published {np.median(efix/ep):.3f} -> free {np.median(efree/ep):.3f}]")
    print(f"{target} {det}: our orbit a {v['orbit']['a']:.4f} inc {v['orbit']['inc']:.3f}; paper a {orb['a']:.4f} inc {orb['inc']:.3f}; LD ours-paper median du1 {np.median(v['ld'][:,0]-ld[:,0]) if ldf else float('nan'):+.4f} du2 {np.median(v['ld'][:,1]-ld[:,1]) if ldf else float('nan'):+.4f}")
    ref = None
    for k, d in rows.items():
        off, oe = L.bar_offset(d, eo, dp, ep)
        # slope of (d - offset - pub)
        s = np.hypot(eo, ep); x = v["wave"] - v["wave"].mean(); diff = d - off/1e6 - dp
        coef, cov = np.polyfit(x, diff, 1, w=1/s, cov="unscaled"); chi = np.sum(((diff - np.polyval(coef, x))/s)**2)/(len(x)-2)
        sl = coef[0]*1e6; sle = np.sqrt(cov[0,0]*chi)*1e6
        ref = off if ref is None else ref
        print(f"  {k:42s} offset {off:+7.1f} +- {oe:4.1f}  slope {sl:+7.1f} +- {sle:5.1f} ({abs(sl)/sle:.1f})  error ratio {np.median(eo/ep):.3f}", flush=True)
