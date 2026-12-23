import sys; sys.path.insert(0,'/scratch/imalsky/miri_err_review/code2')
import pickle,numpy as np
A=pickle.load(open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/new_spectra_check/sim5.pkl','rb'))
rng=np.random.default_rng(1);rm=lambda x:np.sqrt(np.mean(np.square(x)))
for t,(dts,J) in A.items():
    J=J[:34 if t=='WASP-107b' else None]
    print(t,len(J),'dts',np.round(dts,2),'keys',list(J[0])); w=np.array([j['w'] for j in J])
    f=np.array([j['fk'] for j in J]);z=f[:,:,0]/f[:,:,1];e=f[:,:,1];z=z-((z/e).sum(0)/(1/e**2).sum(0))/e
    print('  widths of bins',np.round(np.diff(np.sort(w))[:4],3),'factor %.2f'%rm(z),'per position',np.sqrt(np.mean(z**2,0)).round(2))
    m=np.array([j['ours_red'][0]/j['ours'][1] for j in J]);wh=np.array([j['ours_white'][0]/j['ours'][1] for j in J])
    pf=f[:,:,3]/f[:,:,1]; pw=f[:,:,2]/f[:,:,1]
    print('  noise model at real transit %.2f (white %.2f), at fakes %.2f (white %.2f)'%(rm(m),rm(wh),rm(pf),rm(pw)))
