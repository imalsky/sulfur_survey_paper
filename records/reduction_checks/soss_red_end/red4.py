# velocity-corrected common correction to the CRDS order 1 map, leave-one-out, PASTASOSS comparison, R=100 effect
from red2 import *
ST={'WASP-39b':(217.3266,-3.4445,-58.44,(24.3748,15.0513,6.6111)),'WASP-96b':(1.04664,-47.3606,-1.23,(29.3715,-.2585,-.1991)),'WASP-107b':(188.3862,-10.1462,14.16,(28.9754,-4.6112,-2.1010)),'WASP-166b':(144.875,-20.9824,23.63,(-29.9341,-4.4183,-1.9182)),'TOI-1130b':(286.376,-41.4377,-9.52,(13.9333,24.1614,10.6317))}
def vel(n): r,d,v,u=ST[n];r,d=np.radians([r,d]);return v-np.dot(u,[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)])
ED=np.r_[.86,.93,1.0,1.08,1.16,1.24,1.34,1.44,1.54,1.64,1.74,1.80];W2=[(a,b) for a,b in zip(ED[:-1],ED[1:])]+[(1.95,2.05),(2.05,2.14),(2.14,2.22),(2.22,2.29),(2.29,2.36),(2.36,2.43),(2.43,2.52),(2.52,2.62)]
cw=np.array([(a+b)/2 for a,b in W2]);Z={}
if __name__=='__main__':
    for n in ST:
        v=vel(n);w,F,p,h=visit(n);F=np.where((X>=5)&(X<2043),F[:2048],np.nan);T,g,Ta,ga=VIS[n];ms=[aces(glob.glob(R+f'data/inhouse_reductions/{n}_SOSS/exotedrf/secondpass/pipeline_outputs_directory/Stage3/phoenix_models/lte0{Ta}-{ga:.2f}-0.0*')[0])]+([HS] if n in('WASP-39b','WASP-96b','WASP-166b') else [bt(T,g)]);o=[]
        for m in ms: m=np.interp(gr/(1+v/C),gr,prep(m));q=left(MAP,F,m,((.95,1.35),(1.42,1.78)));c=np.average(q[:,0],weights=q[:,1]**-2.);a=left(MAP+c*1e-3,F,m,W2,nb=40);a[:,0]+=c;o.append(a)
        o=np.array(o);y=np.average(o[:,:,0],axis=0,weights=o[:,:,1]**-2.);e=np.maximum(o[:,:,1].min(0),.05);pa=np.array([((past(X,p)-MAP)*1e3)[(MAP>a)&(MAP<b)].mean() for a,b in W2]);Z[n]=(p,y,e,pa,np.ptp(o[:,:,0],axis=0));print(n,'PWCPOS %.4f velocity on detector %+.1f km/s'%(p,v),'spread between templates median %.2f'%np.median(Z[n][4]))
    k=cw<1.8;c={n:np.average(Z[n][1][k],weights=Z[n][2][k]**-2.) for n in Z};cp={n:np.average(Z[n][3][k],weights=Z[n][2][k]**-2.) for n in Z};Y=np.array([Z[n][1]-c[n] for n in Z]);E=np.array([Z[n][2] for n in Z]);com=np.average(Y,axis=0,weights=E**-2.);P=np.array([Z[n][3]-cp[n] for n in Z])
    print('\nconstants (nm to add to map): measured',{n:round(c[n],2) for n in Z},'PASTASOSS',{n:round(cp[n],2) for n in Z},'measured - PASTASOSS mean %.2f sd %.2f'%(np.mean([c[n]-cp[n] for n in Z]),np.std([c[n]-cp[n] for n in Z])))
    print('  um    common  sd(5 stars) | '+' '.join('%9s'%n for n in Z)+' | PASTASOSS mean')
    for i,x in enumerate(cw): print('%.3f  %+5.2f   %.2f       | '%(x,com[i],Y[:,i].std(ddof=1)),' '.join('%+9.2f'%q for q in Y[:,i]),' | %+.2f'%P[:,i].mean())
    # polynomial in column, leave-one-out
    xc=np.interp(cw,MAP[::-1],X[::-1].astype(float));u=(xc-1024)/1024
    def fitp(ns,deg):
        A=[];b=[];
        for j in ns:
            for i in range(len(cw)): r=np.zeros(len(Z)+deg);r[j]=1;r[len(Z):]=[u[i]**q for q in range(1,deg+1)];A.append(r/E[j,i]);b.append(Y[j,i]/E[j,i])
        A=np.array(A);return np.linalg.lstsq(A,np.array(b),rcond=None)[0][len(Z):]
    for deg in (2,3,4,5,6):
        r=[]
        for j in range(len(Z)): q=fitp([i for i in range(len(Z)) if i!=j],deg);m=np.array([sum(q[a]*x**(a+1) for a in range(deg)) for x in u]);d=Y[j]-m;d-=np.average(d,weights=E[j]**-2.);r.append(d)
        r=np.array(r);print('degree',deg,'leave-one-out rms nm: all %.3f, >2.14 um %.3f (max %.2f)'%(r.std(),np.sqrt((r[:,cw>2.14]**2).mean()),abs(r[:,cw>2.14]).max()))
    dc=Y-Y.mean();print('no shape correction: rms %.3f, >2.14 um %.3f'%(np.array([y-np.average(y,weights=e**-2.) for y,e in zip(Y,E)]).std(),np.sqrt((Y[:,cw>2.14]**2).mean())));rp=Y-P;print('PASTASOSS shape: rms %.3f, >2.14 um %.3f mean %+.2f'%(np.array([y-np.average(y,weights=e**-2.) for y,e in zip(rp,E)]).std(),np.sqrt((rp[:,cw>2.14]**2).mean()),rp[:,cw>2.14].mean()))
    pw=np.array([Z[n][0] for n in Z]);
    for lo,hi in ((2.14,2.29),(2.29,2.62)): q=(cw>lo)&(cw<hi);v=Y[:,q].mean(1);print('red leftover %.2f-%.2f against wheel angle: slope %+.1f nm/deg, r %.2f; PASTASOSS %+.1f nm/deg'%(lo,hi,np.polyfit(pw,v,1)[0],np.corrcoef(pw,v)[0,1],np.polyfit(pw,P[:,q].mean(1),1)[0]))
    q=fitp(range(len(Z)),4);print('degree 4 correction, coefficients of u=(column-1024)/1024, u^1..4, nm:',q.round(3));cur=sum(q[a]*((X-1024)/1024)**(a+1) for a in range(4));cur-=cur[(MAP>.95)&(MAP<1.78)].mean();print({w:round(float(np.interp(w,MAP[::-1],cur[::-1])),2) for w in (.86,.9,1.0,1.1,1.3,1.5,1.7,1.9,2.1,2.166,2.25,2.35,2.45,2.55,2.65,2.75)});np.save('/scratch/imalsky/tmp_redend/cur.npy',cur);pickle.dump((Z,Y,E,com,cw),open('/scratch/imalsky/tmp_redend/red4.pkl','wb'))
