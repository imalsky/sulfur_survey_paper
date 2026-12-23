"""Row 352 in time, pixel by pixel (raw): a step, a drift, or in phase with the transit?"""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *; import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
L=load("WASP-107b"); fs=sorted(glob.glob(W+"raw/WASP-107b_seg*.npz")); r=np.concatenate([np.load(f)["ls"] for f in fs]).astype(float); col=np.arange(4,68); bg=((col>=11)&(col<25))|((col>=48)&(col<60)); r=r-r[:,:,bg].mean(2)[:,:,None]
t=(L["t"]-L["orb"]["t0"])*24; k=np.arange(len(t))>=100
com=r[:,40:66][:,:,(col>=31)&(col<=41)].sum((1,2)); com/=np.median(com)
nb=90; n=(len(t)-100)//nb; tb=t[100:100+n*nb].reshape(n,nb).mean(1); 
def ser(y): y=y/com; y=y/np.median(y); s=1.4826*np.median(abs(np.diff(y)))/2**.5; m=pd.Series(y).rolling(21,center=True,min_periods=5).median().to_numpy(); y=np.where(abs(y-m)>5*s,m,y); return (y[100:100+n*nb].reshape(n,nb).mean(1)-1)*1e6, s/np.sqrt(nb)*1e6
print("time from mid-transit (h)",tb[::2].round(1))
np.set_printoptions(linewidth=250)
for row in (350,351,352,353):
    for c in (35,36,37,38):
        y,s=ser(r[:,row-300,c-4]); print(row,c,"err %.0f"%s,y[::1].round(-1).astype(int)[::2])
fig,ax=plt.subplots(4,1,figsize=(9,10),sharex=True)
for a,row in zip(ax,(350,351,352,353)):
    for c,cl in((35,"C0"),(36,"C3"),(37,"C2"),(38,"C1")): y,s=ser(r[:,row-300,c-4]); a.errorbar(tb,y,s,color=cl,lw=1,label=f"col {c}")
    y,s=ser(r[:,row-300,27:38].sum(1)); a.plot(tb,y,"k",lw=2,label="row"); a.axvspan(-1.37,1.37,color="0.9",zorder=0); a.set_ylabel(f"row {row} (ppm)"); a.set_ylim(-6000,6000)
ax[0].legend(ncol=5); ax[-1].set_xlabel("hours from mid-transit"); fig.savefig(W+"b19.png",dpi=80)
