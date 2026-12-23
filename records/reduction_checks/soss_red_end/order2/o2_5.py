exec(open('o2_2.py').read().split("print('Barat: 2372")[0].split("S={'ours")[0])
own2=lambda k:np.average(own(2,w[k]),axis=0,weights=wt(2,k));ub=[own2(k2)]
import glob as gl
tot={}
for o in (1,2):
    q=h5py.File(gl.glob(A+'/order%d/Stage5_white/*/*/*samples_white.h5'%o)[0]);keys=[];q.visit(keys.append);print(o,keys[:12])
    c=pd.read_csv(gl.glob(A+'/order%d/Stage5_white/*/*/S5_emcee_fitparams_white.csv'%o)[0]);print(c.to_string()[:1500]);print(open(gl.glob(A+'/order%d/Stage5_white/*/*/S5_emcee_lsq_fitparams_white.csv'%o)[0]).read()[:900])
    ch=q['mcmc/chain'][:] if 'mcmc/chain' in q else q[keys[0]][:];lp=q['mcmc/log_prob'][:] if 'mcmc/log_prob' in q else None;tot[o]=(ch,lp);print('chain',ch.shape)
g=pd.read_csv(gl.glob(A+'/exotedrf/firstpass/pipeline_outputs_directory/Stage2/*centroids.csv')[0],comment='#');print(g.iloc[::300].to_string())
print('\n--- orbits of the two orders in every SOSS visit')
for p in sorted(gl.glob(R+'data/inhouse_reductions/*_SOSS/orbit.json')):
    j=json.load(open(p))['detectors'];print(p.split('/')[-2],{o:' '.join('%s %.3f +%.3f -%.3f'%(z,e['median'],e['err_hi'],e['err_lo']) for z,e in j[o]['estimates'].items() if z in ('a','inc','rp')) for o in j if 'estimates' in j[o]})
np.save('/scratch/imalsky/tmp_redend/ch2.npy',tot[2][0][-1500::50].reshape(-1,tot[2][0].shape[-1]))
