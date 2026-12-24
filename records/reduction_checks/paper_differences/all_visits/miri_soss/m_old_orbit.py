import sys, glob, json; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import miri as M, numpy as np
B=M.PAPER/"data/inhouse_reductions"
for t,sup in (("WASP-39b_MIRI_LRS","superseded_20261223_164135"),("WASP-80b_MIRI_LRS","superseded_20261224_032928"),("WASP-107b_MIRI_LRS","superseded_20261224_032928"),("HD209458b_MIRI_LRS","superseded_20261223_215616")):
    V=M.load(t); h=V["held"]; o=json.load(open(B/t/sup/"orbit.json"))["detectors"]["mirimage"]; oc=json.load(open(B/t/sup/"compare.json"))["groups"]["mirimage"]
    old=dict(t0=o["t0_bmjd"],per=h["per"],a=o["a_rs"],inc=o["inc"]); ctrl=M.run(V); v=M.run(V,orbit=old)
    print(t,sup,"old compare off %.1f ratio %.2f"%(oc["offset_ppm"],oc["median_error_ratio_ours_over_published"]),"| old orbit a %.3f b %.4f t0 %.6f; new a %.3f b %.4f t0 %.6f dt0 %.1f s"%(old["a"],old["a"]*np.cos(np.radians(old["inc"])),old["t0"],h["a"],h["a"]*np.cos(np.radians(h["inc"])),h["t0"],(h["t0"]-old["t0"])*86400))
    print("    new data, OLD orbit (lsq shift):",M.summ(M.variant_bar(V,ctrl,v)),"| prod new:",M.summ(M.bar_from(V,V["fits"]["rp"].to_numpy())),flush=True)
