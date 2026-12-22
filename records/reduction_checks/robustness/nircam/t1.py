import sys, time, numpy as np
import rob
T=sys.argv[1]
d=rob.load_visit(T)
dp,ep=rob.production(d)
print(T,'nch',len(dp),'clips',d['clips'],'wclips',d['wclips'],'ramp',d['ramp'],d['ramp_start'],'orbit',d['orbit'])
t0=time.time()
res=[]
ru=d['ramp_start']
for k in range(0,len(dp),max(1,len(dp)//6)):
    r=rob.fit_channel(d['time'],d['flux'][k],d['err'][k],d['mask'][k],d['clips'],d['orbit'],d['ld'][k],ramp=ru if d['ramp'] else None,rp0=np.sqrt(dp[k]/1e6))
    print(k, round(d['wave'][k],3), 'prod',round(dp[k],1),'+-',round(ep[k],1),'lsq',round(r['depth'],1),'+-',round(r['derr'],1),'bound',r['at_bound'],'r1',round(r['r1'],1))
print('t',time.time()-t0)
w=dict(time=d['time'],f=d['fw'],e=d['ew'],mask=d['mw'],clips=d['wclips'],u=d['ldw'],orbit0=d['orbit'],per=d['orbit']['per'],ramp_start=ru,rp0=np.sqrt(np.median(dp)/1e6))
t0=time.time()
r=rob.white_fit([w],ramp=d['ramp'])[0]
print('white',r, 'prod',d['orbit'], d['orbit_json']['rp'],time.time()-t0)
