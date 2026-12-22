import pandas as pd, numpy as np
pd.set_option('display.width',250); pd.set_option('display.max_rows',500)
M=pd.read_csv('metrics.csv')
for (t,o),g in M.groupby(['target','order']):
    print('==',t,o)
    g=g.copy()
    print(g[['alt','offset','slope','S','F','F_window','rms','E','win_S','win_F']].round(2).to_string(index=False))
