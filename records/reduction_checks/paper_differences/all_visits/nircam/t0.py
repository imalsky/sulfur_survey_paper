import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, numpy as np
t=sys.argv[1]
s=C=None
import compare as C
s=C.load_settings(t,"nrcalong"); top=L.topdir(t); otop=L.old_topdir(t)
print(otop, s["period"], s["start_trim_s"], s["spot_windows"], s["tilt_events"])
lcn=L.load(top); lco=L.load(otop)
print(lcn["flux"].shape, lco["flux"].shape, np.abs(lcn["edges"]-lco["edges"]).max(), np.abs(lcn["ld"]-lco["ld"]).max(), "t diff", np.abs(lcn["t"]-lco["t"]).max())
