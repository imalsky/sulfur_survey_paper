import subprocess,sys,io
import numpy as np
R=sys.argv[1]
def get(c):
    t=subprocess.run(['git','-C',R,'show',f'{c}:data/exoplanet_data/exotethys/passbands/MIRILRS_P750L.pass'],capture_output=True,text=True).stdout
    return np.loadtxt(io.StringIO(t))
new=get('46f9845'); old=get('c15b3ce~1'.replace('~1','^'))
print(new.shape,old.shape,new[[0,-1]],old[[0,-1]])
g=np.arange(4.6,12,0.2)
a=np.interp(g*1e4,new[:,0],new[:,1]); b=np.interp(g*1e4,old[:,0],old[:,1])
print(np.round(np.c_[g,a/a.max(),b/b.max()],3))
np.savez(sys.argv[2],new=new,old=old)
