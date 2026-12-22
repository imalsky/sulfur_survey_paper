import numpy as np, rb, orb, batman
v=rb.load('WASP-39b_SOSS','order1')
A,I=orb.literature('WASP-39b'); print('lit',A,I, v['orbit'])
w=orb.white_fit([v],free=('t0',),fixed=dict(a=A,inc=I)); print('white lit fit',w, (w['t0']-v['orbit']['t0'])*86400,'s')
for ch in (10,60,100):
    g=rb.good(v,ch)
    for lab,o in (('prod',v['orbit']),('lit',dict(w))):
        r=rb.fit_channel(v['time'][g],v['flux'][ch][g],v['err'][ch][g],o,v['ld'][ch])
        print(ch,lab,r['depth']*1e6,r['err']*1e6,r['s'])
    # scan t0
    for dt in (-5,-2,0,2,5):
        o=dict(w); o['t0']=w['t0']+dt/1440
        r=rb.fit_channel(v['time'][g],v['flux'][ch][g],v['err'][ch][g],o,v['ld'][ch]); print('  dt',dt,'min s',round(r['s'],3),round(r['depth']*1e6))
