import numpy as np
W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work'
d=np.load(f'{W}/ext_mast.npz'); nb=d['newbad']&np.logical_not(d['bad']); f=nb.mean(0); r=np.load(f'{W}/rows_A.npz'); c=r['trace']
inb=np.array([f[i,int(round(c[i]))-4:int(round(c[i]))+5] for i in range(140,392)])
print('newly flagged fraction by offset from trace',inb.mean(0).round(4))
bad=[(i+140,j-4,round(inb[i,j],2)) for i,j in zip(*np.where(inb>0.02))]; print(len(bad),bad[:80])
b=d['bad'].mean(0); inb=np.array([b[i,int(round(c[i]))-4:int(round(c[i]))+5] for i in range(140,392)]); print('input bad',[(i+140,j-4,round(inb[i,j],2)) for i,j in zip(*np.where(inb>0.5))])
