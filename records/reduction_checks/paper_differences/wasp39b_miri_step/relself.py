"""Is the released spectrum consistent with the released model curves? Depth of each model curve (recovered trace series) minus the published depth."""
import pandas as pd, numpy as np, re
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; o=pd.read_csv(P+"records/reduction_checks/baseline_miri/blue_bins/exp4_recover_regs.csv"); L=open("logs/exact2_fine.log").read(); q=np.array([[float(x) for x in l.replace("+-"," ").split()] for l in open("logs/exact_fine.log").read().split("== no trace")[0].splitlines() if re.match(r"\s*\d+\.\d+\s+\d+\+-",l)])
o["exact"]=q[:,3]; o["exact-model"]=o.exact-o.model_regs; print(o[["wave","pub","epub","model_regs","model-pub","exact","exact-model","resid_rms"]].round(1).to_string())
for n,m in (("5-10",o.wave<10),(">10",o.wave>10)):
    a,b=o["model-pub"][m],o["exact-model"][m]; print(n,"model curve minus published: mean %+.0f rms %.0f, rms in published errors %.2f; exact posterior minus model curve: mean %+.0f rms %.0f"%(a.mean(),(a**2).mean()**.5,((a/o.epub[m])**2).mean()**.5,b.mean(),(b**2).mean()**.5))
