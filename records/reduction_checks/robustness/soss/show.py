import pandas as pd, sys
pd.set_option('display.width',250); pd.set_option('display.max_rows',500)
M=pd.read_csv('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/soss/metrics.csv')
t=sys.argv[1]
c=['order','alt','offset','slope','sig_slope','S','F','F_window','rms','E','Emax','max_bin_sig','win_S','win_F']
print(M[M.target==t][c].round(3).to_string(index=False))
