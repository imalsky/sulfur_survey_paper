from gp5 import *
if __name__=='__main__':
    P=Pool(6);ALL={}
    for t in VIS:
        v=load(t);t0=v.o['t0_bmjd'];u=v.tm[v.use];lo,hi=(u[0]-t0)*24,(u[-1]-t0)*24
        T,_=shape(v,u,v.ld[0]);it=u[T<1-1e-9];h=max(abs((it[0]-t0)*24),abs((it[-1]-t0)*24)) if t!='HD209458b' else 1.536
        dts=np.arange(np.ceil((lo+h)*4)/4,hi-h+1e-6,.25);dts=dts[abs(dts)>=.5] if t!='HD209458b' else np.arange(np.ceil((lo+h)*4)/4,-h,.25)
        J=P.map(job,[(t,i,dts,None) for i in range(len(v.lo))],chunksize=2);J=[j for j in J if 5<=j['w']<=10];ALL[t]=(dts,J)
        print('=====',t,'window rel. to mid h %.2f %.2f half-dur %.2f'%(lo,hi,h),'bins',len(J))
        G=sum(j['g'][:,0] for j in J);it=int(np.argmin(G));a=np.array([j['g'][it,1] for j in J]);w=np.array([j['g'][it,2] for j in J]);g0=[]
        print('  joint tau h',TA[it],'dlnL over grid',(G-G.min()).round(1),'red amp / white(2min bin) median %.2f'%np.median(a),'white scale %.2f'%np.median(w))
        Z=np.array([j['fk'][:,0]/j['fk'][:,1] for j in J]);E=np.array([j['fk'][:,1] for j in J]);Dk=np.array([j['fk'][:,0] for j in J])
        cm=(Dk/E**2).sum(0)/(1/E**2).sum(0);Zc=(Dk-cm)/E
        for k,dt in enumerate(dts): print('   dt %+.2f  z rms %.2f, common removed %.2f  common %+.0f ppm  err %.0f (real %.0f)'%(dt,np.sqrt(np.mean(Z[:,k]**2)),np.sqrt(np.sum(Zc[:,k]**2)/(len(J)-1)),cm[k],np.median(E[:,k]),np.median([j['e'] for j in J])))
        print('   all placements: z rms %.2f, common removed %.2f'%(np.sqrt(np.mean(Z**2)),np.sqrt(np.mean(Zc**2)*len(J)/(len(J)-1))))
    pickle.dump(ALL,open(D_+'gp5.pkl','wb'))
