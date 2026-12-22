"""Prediction: 1/(our raw error over the record's) = the scatter multiplier our own fits find, channel by channel, up to one gain factor."""
import pandas as pd, numpy as np, glob, re
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; er=np.load("eratio.npy"); rows=[]
for f in glob.glob(P+"data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
    t=pd.read_csv(f).set_index("Parameter"); rows.append((int(re.search(r"_ch(\d+)",f)[1]),t.loc["scatter_mult","50th"],t.loc["scatter_mult","84th"]-t.loc["scatter_mult","50th"]))
o=np.array(sorted(rows)); b=np.loadtxt(P+"data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/bins_pub.txt"); w=b.mean(1); wr=5.125+.25*np.arange(28)
j=[int(np.argmin(abs(wr-a))) for a in w]; print("our pub bins",len(w),"largest centre mismatch",abs(wr[j]-w).max())
a=o[:,1]; r=1/(1+er[j]); k=np.median(a/r); print("wave  our scatter_mult  record error/our raw error  ratio/median"); print(np.round(np.c_[w,a,r,a/r/k],3)); print("factor %.3f (sqrt of the gain ratio 4.6/3.1 = %.3f); scatter of the ratio %.3f; correlation %.3f"%(k,(4.6/3.1)**.5,np.std(a/r/k),np.corrcoef(a,r)[0,1]))
