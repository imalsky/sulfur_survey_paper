"""How unusual is the reviewer's wing-core, early-late interaction? The same statistic at every row of the detector (20-row block minus the 20 rows bluer), and which pixels make it. usage: scan.py TAG VISIT"""
import sys
src=open("joint.py").read().split("BANDS={")[0]; exec(src); import os
tk=t[keep]; n=len(tk); L=max(10,int(round(20*16/np.median(np.diff(tk*86400))))); rng=np.random.default_rng(5); IDX=np.array([np.concatenate([np.arange(a,a+L) for a in rng.integers(0,n-L+1,n//L+1)])[:n] for _ in range(1000)])
R1=o["r1"] or 30.; T=transit(tk,o,u,o["rp"]); dd=o["rp"]**2; dT=(transit(tk,o,u,np.sqrt(dd+1e-5))-transit(tk,o,u,np.sqrt(dd-1e-5)))/2e-5; X=np.column_stack([dT,T,T*(tk-tk.mean()),T*np.exp(-R1*(tk-tk[0]))]); H=np.linalg.pinv(X)
ci=lambda *r:np.isin(cols,np.concatenate([np.arange(a,b) for a,b in r])); sd=BG/BG.sum(); K={"core":ci((35,38))-3*sd,"wing":ci((31,35),(38,42))-8*sd,"left":ci((31,35))-4*sd,"right":ci((38,42))-4*sd}
ser={}
for wn in ("early","late","all"):
    wi=list(WIN[wn]); a=np.einsum("iwrc,w->irc",C[:,wi],(dg[wi]/dg[wi].sum()).astype(np.float32))[keep]
    for k,h in K.items(): ser[wn,k]=(a@h.astype(np.float32)).astype(float)
nr=len(R0); N=20
def blk(y,r): s=y[:,r:r+N].sum(1); s=s/np.median(s); q=s-median_filter(s,21); g=abs(q)<5*1.4826*np.median(abs(q)); s=np.where(g,s,median_filter(s,21)); c=H@s; e=s-X@c; return (dd+c[0]/c[1])*1e6,(e[IDX]@H[0])/c[1]*1e6
V={}
for key,y in ser.items(): q=[blk(y,r) for r in range(nr-N+1)]; V[key]=(np.array([a for a,_ in q]),np.array([b for _,b in q]))
def I(i): return V["early","wing"][i]-V["early","core"][i]-V["late","wing"][i]+V["late","core"][i]
def con(f,s=-1): a=f(0); b=f(1); return a[:-N]-a[N:],b[:-N]-b[N:]   # redder minus bluer depends on row order below
rr=rows[R0]; red_first=W[0]>W[-1]; v,b=con(I); e=b.std(1); zz=v/e; mx=abs((b-b.mean(1,keepdims=True))/e[:,None]).max(0)
print("=====",tag,"rows",rr[0],rr[-1],"redder rows first:",bool(red_first)); print("interaction (wing-core, early-late), rows r..r+19 minus r+20..r+39, z at each r:",[(int(rr[i]),int(v[i]),round(float(zz[i]),1)) for i in range(0,len(v),5)])
i=np.argmax(abs(zz)); print("largest |z| %.2f at row %d, chance over all rows %.4f"%(abs(zz[i]),rr[i],(mx>=abs(zz[i])).mean()))
J=lambda k:(lambda i:V["all",k][i])
for k in ("core","wing","left","right"): v,b=con(J(k)); j=int(np.where(rr==222)[0][0]) if 222 in rr else 0; print("fall at row 242 (222-241 minus 242-261), %-5s %+.0f +- %.0f"%(k,v[j],b[j].std()))
# plain drop, group windows, scan
for wn in ("early","late"):
    f=lambda i:(V[wn,"core"][i]); v,b=con(f); j=int(np.where(rr==222)[0][0]); print("fall in core columns, groups",wn,"%+.0f +- %.0f"%(v[j],b[j].std()))
f=lambda i:V["late","core"][i]-V["early","core"][i]; v,b=con(f); e=b.std(1); mx=abs((b-b.mean(1,keepdims=True))/e[:,None]).max(0); i=np.argmax(abs(v/e)); print("late-early core: largest |z| %.2f at row %d, chance %.3f"%(abs(v/e)[i],rr[i],(mx>=abs(v/e)[i]).mean()))
# which columns carry the wing interaction at the reviewer's bands
b1=(W>=10)&(W<10.5); b2=(W>=10.5)&(W<11)
for c0 in range(31,42):
    out=[]
    for wn in ("early","late"):
        wi=list(WIN[wn]); a=np.einsum("iwr,w->ir",C[:,wi][:,:,:,c0-11],(dg[wi]/dg[wi].sum()).astype(np.float32))[keep]-np.einsum("iwrc,w,c->ir",C[:,wi],(dg[wi]/dg[wi].sum()).astype(np.float32),sd.astype(np.float32))[keep]
        for bb in (b1,b2): s=a[:,bb].sum(1).astype(float); s/=np.median(s); cc=H@s; e=s-X@cc; out.append(((dd+cc[0]/cc[1])*1e6,(e[IDX]@H[0])/cc[1]*1e6))
    print("col",c0,"early-late of (10-10.5 minus 10.5-11): %+.0f +- %.0f"%(out[0][0]-out[1][0]-out[2][0]+out[3][0],(out[0][1]-out[1][1]-out[2][1]+out[3][1]).std()))
