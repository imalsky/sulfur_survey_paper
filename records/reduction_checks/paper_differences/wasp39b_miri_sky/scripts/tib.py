from lib import *
import h5py
z=np.load(R/'rec_lc.npz'); t,f,e,m=(z['Tib_'+a] for a in 'tfem'); np.set_printoptions(linewidth=200,precision=5,suppress=True)
for c in(0,2,10,19): b=np.where(m[c]<.9)[0]; print(c,'model < 0.9 at',len(b),b[:12],m[c][b[:5]],f[c][b[:5]],e[c][b[:5]],'flux<.9',(f[c]<.9).sum())
with h5py.File(glob.glob(str(W/'rec/Fig*/Tiberius-white*'))[0]) as h:
    for k in h: print(k,h[k][:3],h[k][740:743])
with h5py.File(glob.glob(str(W/'rec/Fig*/SPARTA-white*'))[0]) as h:
    for k in h: print(k,h[k][:3],h[k][740:743])
