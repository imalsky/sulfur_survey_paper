"""Does the rerun change anything but the orbit? Refit our current Stage 4 pub light curves (least squares, as the pass bar)
at (a) the current orbit and (b) the orbit of the compare.json before the full rerun; compare each with the offset
compare.json held then. Also reports the white-light depth change and the slope."""
import json, subprocess, sys
import numpy as np
import lib as L
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
visits = sys.argv[1:]
for target in visits:
    new = json.load(open(P + f"data/inhouse_reductions/{target}/compare.json"))
    old = json.loads(subprocess.run(["git", "-C", P, "show", f"d5ed2f0b^:data/inhouse_reductions/{target}/compare.json"], capture_output=True, text=True, check=True).stdout)
    for det in new["groups"]:
        v = L.our_visit(target, det)
        o_new, o_old = new["orbit"][det], old["orbit"][det]
        orb_old = dict(v["orbit"], t0=o_old["t0_bjd_tdb"] - 2400000.5, a=o_old["a_rs"], inc=o_old["inc"])
        kw = dict(steps=v["steps"], ramp=False)
        a = (v["time"], v["flux"], v["err"], v["mask"])
        d1 = L.fit_all(*a, v["orbit"], v["ld"], **kw)[0]
        d0 = L.fit_all(*a, orb_old, v["ld"], **kw)[0]
        eo, ep, dp = v["e_ours"], v["e_pub"], v["d_pub"]
        off1, _ = L.bar_offset(d1, eo, dp, ep); off0, _ = L.bar_offset(d0, eo, dp, ep)
        print(f"{target} {det}: now(compare.json) {new['groups'][det]['offset_ppm']:+.1f}  refit current orbit {off1:+.1f} | before(compare.json) {old['groups'][det]['offset_ppm']:+.1f}  refit old orbit {off0:+.1f} | "
              f"change now-before {new['groups'][det]['offset_ppm']-old['groups'][det]['offset_ppm']:+.1f}, refit change {off1-off0:+.1f}; "
              f"white rp^2 change {1e6*(o_new['rp']**2-o_old['rp']**2):+.1f} ppm; a/R* {o_old['a_rs']:.4f}->{o_new['a_rs']:.4f} inc {o_old['inc']:.3f}->{o_new['inc']:.3f}", flush=True)
