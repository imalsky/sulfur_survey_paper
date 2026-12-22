import re
s=open('t4.py').read(); s=s[:s.index('med=np.nanmedian(co0')]
s=s.replace("return hp((W*S).sum(0),41)/np.median(z['dep'])*100","return S")
s+='''
med=np.nanmedian(co0[:,4:60,100:1700],(1,2)); flat=np.broadcast_to(med[:,None,None],co0.shape)
def dd(S):
    y=hp((W*S).sum(0),41)/np.median(z['dep'])*100; return y
Sl,Sf=run("0211",co0),run("0211",flat); fi,la=run("0211",co0,np.eye(ng)[1]-np.eye(ng)[0]),run("0211",co0,np.eye(ng)[-1]-np.eye(ng)[-2])
np.savez(f"lin_{v}.npz",x=xs,yl=dd(Sl),yf=dd(Sf),fi=dd(fi),la=dd(la),saved=s,n=z['nv'],r0=np.median(z['dep']))
'''
s=s.replace("def run(sbn,coef,cmb=ols):","def run(sbn,coef,cmb=ols):",1)
open('t7r.py','w').write(s)
