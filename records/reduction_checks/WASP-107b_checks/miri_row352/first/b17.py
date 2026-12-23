import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *
z=np.load(W+"b16_prod.npz"); nm=list(z["names"]); print("our fit error of bin 13 over the mean of bins 12, 14:"); [print("  %-80s %.2f"%(n,z[str(i)][13,1]/np.mean(z[str(i)][[12,14],1]))) for i,n in enumerate(nm)]
print("published: Eureka! 1.14 CASCADe 1.22 TEATRO 1.19 Welbanks 1.72")
