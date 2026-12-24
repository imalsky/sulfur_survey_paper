import sys, json, glob, os; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib2 as L, numpy as np
BASE="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
jobs=[("WASP-107b_SOSS","order1"),("WASP-107b_SOSS","order2"),("WASP-166b_SOSS","order1"),("TOI-1130b_SOSS","order1"),("WASP-96b_SOSS","order1"),("WASP-96b_SOSS","order2"),("HAT-P-12b_SOSS","order1"),("HAT-P-12b_SOSS","order2")]
for t,d in jobs:
    sup=[x for x in sorted(glob.glob(BASE+t+"/superseded_*")) if os.path.exists(x+"/compare.json") and glob.glob(x+"/"+d+"/Stage4_pub")][-1]
    root=os.path.basename(sup); oc=json.load(open(sup+"/compare.json")); oo=json.load(open(sup+"/orbit.json"))
    V=L.setup(t,d); O=L.setup(t,d,root=root)
    print("==",t,d,root,"old compare off %.1f ratio %.2f stage3rev %s"%(oc["groups"][d]["offset_ppm"],oc["groups"][d]["median_error_ratio_ours_over_published"],oc.get("stage3_revision")))
    print("  orbit old a %.4f inc %.4f b %.4f t0 %.6f | new a %.4f inc %.4f b %.4f t0 %.6f"%(O["held"]["a"],O["held"]["inc"],O["held"]["a"]*np.cos(np.radians(O["held"]["inc"])),O["held"]["t0"],V["held"]["a"],V["held"]["inc"],V["held"]["a"]*np.cos(np.radians(V["held"]["inc"])),V["held"]["t0"]), "steps old/new",O["steps"],V["steps"], "n kept",O["kept"].sum(),V["kept"].sum(), "nint",O["t"].size,V["t"].size)
    ok=O["edges"].shape==V["edges"].shape and np.allclose(O["edges"],V["edges"])
    print("  bins same:",ok, " LD median diff", np.median(V["ld"]-O["ld"],axis=0) if ok else None)
    if not ok: continue
    print("  old/old    ",L.summ(L.bar(O,L.fit(O))))
    print("  oldLC/neworbit",L.summ(L.bar(O,L.fit(O,orbit=V["held"]))))
    print("  newLC/oldorbit",L.summ(L.bar(V,L.fit(V,orbit=O["held"]))))
    print("  new/new    ",L.summ(L.bar(V,L.fit(V))))
