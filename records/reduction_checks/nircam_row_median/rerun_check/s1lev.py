"""Eureka! Stage 1 with the visit's own control file, one raw segment at a time; keeps only each row's level (median of the unlit columns, as
nircam_rows.py takes it) and deletes the images. usage: s1lev.py VISIT FIRST,LAST NCORES SEG ..."""
import glob,os,re,shutil,sys,time,numpy as np
from astropy.io import fits
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper"; OUT=os.environ["ROW_LEVELS"]; vis,cols,nc=sys.argv[1:4]; a,b=(int(x) for x in cols.split(",")); T=f"{P}/data/inhouse_reductions/{vis}"
def setk(t,k,v):
    t,n=re.subn(rf"(?m)^{k}\s+.*$",f"{k} {v}",t); assert n==1,(k,n); return t
from eureka.S1_detector_processing.s1_process import rampfitJWST
if __name__=="__main__":
    src=open(glob.glob(f"{T}/ecf/nrcalong/s1/S1_*.ecf")[0]).read()
    for seg in sys.argv[4:]:
        t0=time.time(); top=f"{OUT}/{vis}_{seg}/"; shutil.rmtree(top,ignore_errors=True); os.makedirs(top+"uncal"); os.makedirs(top+"ecf")
        u=glob.glob(f"{T}/uncal/*-seg{seg}_nrcalong_uncal.fits")[0]; os.symlink(os.path.realpath(u),top+"uncal/"+os.path.basename(u)); t=src
        for k,x in {"topdir":top,"inputdir":"uncal/","outputdir":"Stage1/","maximum_cores":f"'{nc}'","ncpu":nc,"isplots_S1":"0"}.items(): t=setk(t,k,x)
        open(top+"ecf/S1_x.ecf","w").write(t); rampfitJWST("x",ecf_path=top+"ecf/")
        for f in glob.glob(top+"Stage1/*/*rateints.fits"):
            with fits.open(f,memmap=False) as h: d=h["SCI"].data[:,:,a:b].astype(np.float64); q=h["DQ"].data[:,:,a:b]; n0=h[0].header["INTSTART"]
            d[(q&1)!=0]=np.nan; np.savez(f"{OUT}/{vis}_{seg}.npz",lev=np.nanmedian(d,2),n0=n0); os.remove(f)
        print("DONE",vis,seg,round(time.time()-t0),flush=True)
