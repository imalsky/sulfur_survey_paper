"""Swap pieces of supreme-SPOON (source at 40a112c932, 2022-10-16) into our V5 chain, one at a time. Everything is held in memory.
usage: emul.py CORES VARIANT...   variants: ctl[:noint,badpix] oof bg jump full"""
import sys, os, copy, fcntl, shutil, time, glob
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/860b015/code/reduction_pipeline")
import numpy as np, bottleneck as bn
from pathlib import Path
from scipy.ndimage import median_filter
import soss_stage123 as M
FO="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/soss"; H=os.environ["EMUL_ROOT"]
RAW="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/860b015/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy"
STEPS=set(M.STAGE1_STEPS)|set(M.STAGE2_STEPS); _c=M.check_signature
M.check_signature=lambda fn,k:_c(fn,{a:b for a,b in k.items() if a not in STEPS})
def wlc_of(cube,base):
    post=cube[:,-1,20:60,1500:1550] if cube.ndim==4 else cube[:,20:60,1500:1550]
    ts=np.nansum(post,axis=(1,2)); ts=ts/np.nanmedian(ts[base]); return median_filter(ts,int(0.02*len(cube)))
def join(files,att="data"): return np.concatenate([getattr(f,att) for f in files],0)
def base_ints(b): b=np.abs(b); return np.concatenate([np.arange(b[0]),np.arange(b[1])-b[1]])
def spoon_oof(orig):   # stage1.py 581-774: no trace mask, no outlier map, even and odd rows, light curve from the frames
    def f(datafiles,baseline_ints,background=None,**kw):
        if datafiles[0].data.ndim!=4: return orig(datafiles,baseline_ints=baseline_ints,background=background,**kw)
        cube=join(datafiles); b=base_ints(baseline_ints); deep=bn.nanmedian(cube[b],axis=0); ts=wlc_of(cube,b); out=[]; k=0
        for m in datafiles:
            r=m.copy(); d=np.array(m.data,copy=True)
            for i in range(len(d)):
                sub=d[i]-deep*ts[k]; dc=np.zeros_like(sub)
                dc[:,::2]=bn.nanmedian(sub[:,::2],axis=1)[:,None,:]; dc[:,1::2]=bn.nanmedian(sub[:,1::2],axis=1)[:,None,:]
                d[i]-=np.where(np.isfinite(dc),dc,0); k+=1
            if background is not None: d+=background
            r.data=d.astype(np.float32); out.append(r)
        print("SPOON group 1/f done",flush=True); return out
    return f
def spoon_bg(orig):    # stage1.py 469-578: median over all integrations, x 250-500, y 210-250, second-quartile median, not added back
    def f(datafiles,background_model,baseline_ints,**kw):
        if datafiles[0].data.ndim!=4: return orig(datafiles,background_model,baseline_ints=baseline_ints,**kw)
        model=np.load(RAW,allow_pickle=False); deep=bn.nanmedian(join(datafiles),axis=0); ms=np.zeros_like(deep)
        for g in range(len(deep)):
            x0=int(os.environ['BGX0']); r=deep[g,210:250,x0:500]/model[210:250,x0:500]; q1,q2=np.nanpercentile(r,25),np.nanpercentile(r,50); s=np.nanmedian(r[(r>q1)&(r<q2)]); ms[g]=model*s; print("SPOON group bg scale",g+1,round(float(s),4),flush=True)
        out=[]
        for m in datafiles: r=m.copy(); r.data=(m.data-ms).astype(np.float32); out.append(r)
        return out,np.zeros_like(ms)
    return f
def spoon_jump(S1):    # JumpStep of the jwst pipeline up the ramp at 5 sigma, nothing in time
    def run(self,**kw):
        from jwst.pipeline import calwebb_detector1
        out=[]
        for s in self.datafiles: out.append(calwebb_detector1.jump_step.JumpStep.call(s,save_results=False,rejection_threshold=5.,maximum_cores="none",minimum_sigclip_groups=len(s.data)+100))
        print("jump fraction",[float(((o.groupdq&4)>0).mean()) for o in out],flush=True); return out
    return run
def spoon_badpix(datafiles,baseline_ints,**kw):   # stage2.py 274-420 + stage3.py: 3-sigma row box of 4, then every dq pixel from the scaled deep frame
    cube=join(datafiles).copy(); dq=join(datafiles,"dq").copy(); err=join(datafiles,"err").copy(); b=base_ints(baseline_ints); ts=wlc_of(cube,b)
    for it in range(3):
        deep=bn.nanmedian(cube[b],axis=0); ny,nx=deep.shape; med=np.empty_like(deep); std=np.empty_like(deep)
        for i in range(nx): w=deep[:,max(i-2,0):min(i+2,nx-1)]; med[:,i],std[:,i]=np.nanmedian(w,1),np.nanstd(w,1)
        hit=(np.abs(deep-med)>=3*std)|np.isnan(deep); bad=hit.copy(); bad[1:]|=hit[:-1]; bad[:-1]|=hit[1:]; bad[:,1:]|=hit[:,:-1]; bad[:,:-1]|=hit[:,1:]
        print("SPOON badpix iteration",it,"flagged",int(hit.sum()),flush=True)
        if not hit.any(): break
        cube[:,bad]=(np.where(np.isfinite(med),med,0)[bad])[None,:]*ts[:,None]; dq[:,bad]=0
    deep=bn.nanmedian(cube[b],axis=0); deep=np.where(np.isfinite(deep),deep,0); n=0
    for i in range(len(cube)): z=(dq[i]!=0)|np.logical_not(np.isfinite(cube[i])); cube[i][z]=(deep*ts[i])[z]; n+=z.sum()
    print("SPOON dq pixels replaced, fraction",n/cube.size,flush=True); err=np.where(np.isfinite(err),err,np.nanmedian(err)); dq[:]=0
    cube[:,:,:5]=0; cube[:,:,-5:]=0; cube[:,-5:]=0; out=[]; k=0
    for m in datafiles: r=m.copy(); n=len(m.data); r.data,r.err,r.dq=cube[k:k+n],err[k:k+n],dq[k:k+n]; k+=n; out.append(r)
    return out,deep
def stage23(name,res,c,noint,skipbg,badpix):
    os.environ["CRDS_CONTEXT"]="jwst_1293.pmap"
    from exotedrf import stage2 as S2
    c=dict(c); orig=S2.badpixstep
    if noint: c["OneOverFStep_int"]="skip"
    if skipbg: c["BackgroundStep"]="skip"
    if badpix: S2.badpixstep=spoon_badpix
    k=M.stage_kwargs(2,c); W=f"{H}/{name}"; os.makedirs(W+"/pipeline_outputs_directory/Stage3",exist_ok=True); os.chdir(W)
    r=M.run_groups(2,M.GROUPS["2"],[m.copy() for m in res],k); S2.badpixstep=orig
    if name in os.environ.get("EMUL_CUBES","").split(","): np.save(W+"/cube_tmp.npy",join(r).astype(np.float32)); os.replace(W+"/cube_tmp.npy",W+"/cube.npy")
    with open(H+"/stage3.lock","w") as L:
        fcntl.flock(L,fcntl.LOCK_EX); os.makedirs("pipeline_outputs_directory/Stage2",exist_ok=True)
        M.save_models(r,Path("pipeline_outputs_directory/Stage2"),"badpixstep.fits")
        shutil.copytree("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/exotedrf/secondpass/pipeline_outputs_directory/Stage3/phoenix_models","pipeline_outputs_directory/Stage3/phoenix_models",dirs_exist_ok=True)
        M.stage_function(3)(sorted(glob.glob("pipeline_outputs_directory/Stage2/*badpixstep.fits")),**M.stage_kwargs(3,c))
        for p in glob.glob("pipeline_outputs_directory/Stage2/*badpixstep.fits"): os.remove(p)
        shutil.rmtree("pipeline_outputs_directory/Stage3/phoenix_models")
    open(f"{H}/{name}.DONE","w").close(); print(name,"DONE",time.ctime(),flush=True)
def ramp_by_segment(r,k,W,core):   # same step on each file in its own process; files are independent
    from jwst import datamodels
    pid={}
    for j,m in enumerate(r):
        i=os.fork()
        if i==0:
            code=1
            try:
                os.sched_setaffinity(0,{core+j}); q=M.run_groups(1,[["RampFitStep","GainScaleStep"]],[m],k); assert len(q)==1; q[0].save(f"{W}/rate{j}.fits",overwrite=True); code=0
            except BaseException: import traceback; traceback.print_exc()
            finally: sys.stdout.flush(); os._exit(code)
        pid[i]=j
    bad=[]
    while pid:
        i,st=os.wait(); j=pid.pop(i); bad+=[j] if st else []
    if bad: raise RuntimeError(f"ramp fit failed for files {bad}")
    out=[]
    for j in range(len(r)): m=datamodels.open(f"{W}/rate{j}.fits"); out.append(m.copy()); out[-1].meta.filename=r[j].meta.filename; m.close(); os.remove(f"{W}/rate{j}.fits")
    print("ramp fits read back",[(type(o).__name__,o.data.shape) for o in out],flush=True); return out
def child(v,base,c,core):
    os.sched_setaffinity(0,{core}); f=os.open(f"{H}/{v.replace(':','_').replace(',','_')}.log",os.O_WRONLY|os.O_CREAT|os.O_TRUNC); os.dup2(f,1); os.dup2(f,2)
    from exotedrf import stage1 as S1, stage2 as S2
    n,_,extra=v.partition(":"); p={"oof","bg","jump","badpix","noint"} if n=="full" else {"bg","jump","noint"} if n=="paper" else {n}
    if n not in ("ctl","oof","bg","jump","full","paper"): raise ValueError(n)
    if "oof" in p: S1.oneoverfstep_scale=spoon_oof(S1.oneoverfstep_scale)
    if "bg" in p: S2.backgroundstep=spoon_bg(S2.backgroundstep)
    if "jump" in p: S1.JumpStep.run=spoon_jump(S1)
    os.makedirs(f"{H}/{n}",exist_ok=True); os.chdir(f"{H}/{n}"); k=M.stage_kwargs(1,c)
    r=M.run_groups(1,[["OneOverFStep"],["LinearityStep"],["JumpStep"]],base,k); base.clear(); r=ramp_by_segment(r,k,f"{H}/{n}",core)
    stage23(n,r,c,"noint" in p,"bg" in p,"badpix" in p)
    for e in filter(None,extra.split(",")): stage23(f"{n}_{e}",r,c,e=="noint" or "noint" in p,"bg" in p,e=="badpix")
if __name__=="__main__":
    import logging; logging.basicConfig(stream=sys.stdout,level=logging.INFO,format="%(asctime)s %(message)s",force=True)
    cores=[int(x) for x in sys.argv[1].split(",")]; vs=sys.argv[2:]; assert len(cores)>=len(vs)
    from exotedrf.utils import parse_config, unpack_input_dir
    M.no_multiprocessing_locks(); c=parse_config(os.environ.get("EMUL_CFG",FO+"/V5_ers_order_box25.yaml")); c["input_dir"]=os.environ.get("EMUL_INPUT",c["input_dir"]); c["soss_timeseries"]=os.environ.get("EMUL_WLC",c["soss_timeseries"]); print("input",c["input_dir"],"wlc",c["soss_timeseries"],flush=True); os.makedirs(H+"/base",exist_ok=True); os.chdir(H+"/base")
    unc=[str(x) for x in unpack_input_dir(c["input_dir"],mode=c["observing_mode"],filetag=c["input_filetag"],filter_detector=c["filter_detector"])]
    base=M.run_groups(1,M.GROUPS["1a"][:5],M.open_ramps(unc),M.stage_kwargs(1,c)); [m.data for m in base],[m.groupdq for m in base],[m.pixeldq for m in base],[m.err for m in base]
    print("base ready",base[0].data.shape,flush=True); pid={}
    if len(vs)==1: child(vs[0],base,c,cores[0]); sys.exit(0)
    for v,q in zip(vs,cores):
        i=os.fork()
        if i==0:
            code=1
            try: child(v,base,c,q); code=0
            except BaseException: import traceback; traceback.print_exc(); open(f"{H}/{v.partition(':')[0]}.FAILED","w").close()
            finally: sys.stdout.flush(); os._exit(code)
        pid[i]=v; time.sleep(60)
    while pid: i,s=os.wait(); print(pid.pop(i),"exit",s,time.ctime(),flush=True)
