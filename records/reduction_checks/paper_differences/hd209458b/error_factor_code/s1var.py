"""HD 209458b, one segment: Eureka! Stage 1 with Xue et al.'s stated settings (group-level background, jump 6) and one change per variant.
usage: s1var.py FLT(444|322) SEG NCORES VARIANT ..."""
import glob,os,re,shutil,sys,time
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper"; flt,seg,nc=sys.argv[1:4]
T=f"{P}/data/inhouse_reductions/HD209458b_F{ {'444':'444W','322':'322W2'}[flt] }"; H=f"{P}/scratch/cause_hunt/hd209/s1"
def setk(t,k,v):
    t,n=re.subn(rf"(?m)^{k}\s+.*$",f"{k} {v}",t); assert n==1,(k,n); return t
B={"grouplevel_bg":"True","bg_y1":"20","bg_y2":"47","jump_rejection_threshold":"6.0"}
V={"base":{},"norefpix":{"skip_refpix":"True"},"noglbs":{"grouplevel_bg":"False"},"deg1":{"bg_deg":"1"},"std":{"bg_method":"std"},"norefpix_noglbs":{"skip_refpix":"True","grouplevel_bg":"False"},"nojump":{"skip_jump":"True"},"row":{"bg_row_by_row":"True"}}
from eureka.S1_detector_processing.s1_process import rampfitJWST
if __name__=="__main__":
    src=open(glob.glob(f"{T}/ecf/nrcalong/s1/S1_*.ecf")[0]).read()
    for v in sys.argv[4:]:
        t0=time.time(); top=f"{H}/{flt}_{seg}_{v}/"; shutil.rmtree(top,ignore_errors=True); os.makedirs(top+"uncal"); os.makedirs(top+"ecf")
        u=glob.glob(f"{T}/uncal/*-seg{seg}_nrcalong_uncal.fits")[0]; os.symlink(u,top+"uncal/"+os.path.basename(u)); t=src
        for k,x in {**B,**V[v],"topdir":top,"inputdir":"uncal/","outputdir":"Stage1/","maximum_cores":f"'{nc}'","ncpu":nc,"isplots_S1":"0"}.items(): t=setk(t,k,x)
        open(top+"ecf/S1_x.ecf","w").write(t); rampfitJWST("x",ecf_path=top+"ecf/"); print("DONE",flt,seg,v,round(time.time()-t0),flush=True)
