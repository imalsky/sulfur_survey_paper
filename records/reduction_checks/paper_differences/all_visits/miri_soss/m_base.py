import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import miri as M, numpy as np, time
for t in ("HD209458b_MIRI_LRS","WASP-107b_MIRI_LRS","WASP-39b_MIRI_LRS","WASP-80b_MIRI_LRS"):
    t0=time.time(); V=M.load(t); g=M.bar_from(V,V["fits"]["rp"].to_numpy()); print(t,M.summ(g),"nch",len(V["flux"]),"clip",V["clip"],"orbit",V["held"])
    c=M.run(V); gc=M.bar_from(V,c["rp"].to_numpy(),c["err"].to_numpy()/ (2*c["rp"].to_numpy()),c["err"].to_numpy()/(2*c["rp"].to_numpy()))
    print("   lsq control (no GP/ypos/ywidth):",M.summ(gc),"| lsq-vs-production depth mean %.1f rms %.1f ppm; lsq err / production err median %.2f"%(1e6*np.mean(c["depth"]-V["fits"]["rp"]**2),1e6*np.std(c["depth"]-V["fits"]["rp"]**2), np.median(c["err"].to_numpy()/(2*V["fits"]["rp"].to_numpy()*0.5*(V["fits"]["err_lo"].to_numpy()+V["fits"]["err_hi"].to_numpy())))), "%.0fs"%(time.time()-t0),flush=True)
