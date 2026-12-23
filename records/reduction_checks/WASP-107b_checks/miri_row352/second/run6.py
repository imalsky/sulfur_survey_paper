from sim5 import *
SP={'WASP-80b':[(59846.202213,59846.207459)]}
if __name__=='__main__':
    P=Pool(6);ALL={}
    old=pickle.load(open(D_+'gp5.pkl','rb'))
    import tomli
    tg=tomli.load(open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline/targets.toml','rb'));SP={k:[(s['start_bmjd'],s['end_bmjd']) for s in tg[k+'_MIRI_LRS'].get('spot_windows',[])] for k in VIS};print(SP)
    for t in VIS:
        dts,J0=old[t];jb=[(t,j['i'],dts,'used',SP[t]) for j in J0]
        if t=='WASP-107b': jb.append((t,13,dts,'all',SP[t]))
        J=P.map(job2,jb,chunksize=1);ALL[t]=(dts,J);JJ=J[:len(J0)];r=lambda a,m:np.array([j[a] for j in m]);rm=lambda x:np.sqrt(np.mean(np.square(x)))
        p=r('p',JJ);print('=====',t,'red amp (0.1 h, 1 h, white) median',np.median(p,0).round(2),'rms',np.sqrt(np.mean(p**2,0)).round(2))
        for m in JJ[0]['modes']:
            a=r(m,JJ);w=r(m+'_white',JJ);d=r(m+'_red',JJ);print('  %-6s formal err med %.0f | sim white: scatter/formal %.2f | sim red: %.2f (bin median %.2f)'%(m,np.median(a[:,1]),rm(w[:,0]/a[:,1]),rm(d[:,0]/a[:,1]),np.median(d[:,0]/a[:,1])))
        f=r('fk',JJ);z=f[:,:,0]/f[:,:,1];print('  fake z rms data ours: all %.2f'%rm(z),'by dt',np.sqrt(np.mean(z**2,0)).round(2));print('     predicted white',rm(f[:,:,2]/f[:,:,1]).round(2),' red all %.2f'%rm(f[:,:,3]/f[:,:,1]),'by dt',np.sqrt(np.mean((f[:,:,3]/f[:,:,1])**2,0)).round(2))
        away=abs(dts)>=1.0;print('     |dt|>=1 h: data %.2f pred %.2f'%(rm(z[:,away]),rm((f[:,:,3]/f[:,:,1])[:,away])))
        k=4
        for m in JJ[0]['modes'][1:]: zz=f[:,:,k]/f[:,:,k+1];print('     fake z rms with %s: %.2f, |dt|>=1: %.2f'%(m,rm(zz),rm(zz[:,away])),'by dt',np.sqrt(np.mean(zz**2,0)).round(2),'err',np.median(f[:,:,k+1],0).round(0));k+=2
        if t=='WASP-107b':
            for j in (JJ[13],J[-1]): print('   bin 6.90',j['ours'],'red factor',j['ours_red'][0]/j['ours'][1],'fake z rms',rm(j['fk'][:,0]/j['fk'][:,1]),'p',j['p'],'dyrek model',j['dyrek'],j['dyrek_red'])
    pickle.dump(ALL,open(D_+'sim5.pkl','wb'))
