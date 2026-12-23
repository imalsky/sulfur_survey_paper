import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *; from scipy.stats import norm, binom
for lab,z in (("formal",3.32),("both errors x fake factor (1.88 ours, 1.74 theirs)",1.84),("ours only x 1.88",2.16),("+377 ppm over sd 222 = placebo 175 with other-bin scatter 136",377/222)): p=2*norm.sf(z); print(f"{lab}: |z| {z:.2f} p {p:.4f}; expected among 34 {34*p:.2f}; P(at least one) {1-(1-p)**34:.2f}")
p=2*norm.sf(2); print("P(>=3 of 34 beyond 2 sigma)",round(binom.sf(2,34,p),2)," P(>=2)",round(binom.sf(1,34,p),2)); 
print("two known bins, corrected errors: 5.10 um 2.16 -> %.2f, 7.62 um -2.11 -> %.2f"%(2.16/2.29,-2.11/1.76))
