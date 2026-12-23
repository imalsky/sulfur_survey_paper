import sys; sys.path.insert(0,'/scratch/imalsky/miri_err_review')
from rl import *
for v in VISITS:
    L=load(v); t=(L['t']-L['orb']['t0']+.5*0)*24; k=L['keep']
    q0,l0=shape(L,6.9,L['t'],.02)
    it=t[l0<-1e-6]
    ecf=glob.glob(P+f"data/inhouse_reductions/{v}_MIRI_LRS/mirimage/Stage5_pub/chunk00/S5_*/ap*/*.ecf")[0]
    print(v,L['orb'],'all t %.2f..%.2f'%(t[0],t[-1]),'kept %.2f..%.2f'%(t[k][0],t[k][-1]),'in-transit pts range',(it.min().round(2),it.max().round(2)) if len(it) else None,'median q0 ingress',re.search(r'manual_clip.*',open(ecf).read())[0][:80], 'max gap h %.2f'%np.max(np.diff(t[k])))
