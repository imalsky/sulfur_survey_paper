"""LTT 9779b slopes with the pointing glitch of integrations 856-857 left out, every arm. glitch.py ROOT DET"""
import sys; ROOT,det=sys.argv[1:3]
sys.path.insert(0,ROOT+"/code/reduction_pipeline")
import compare, least_squares_fit, reduce
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L, numpy as np
from score import score,line
v=L.our_visit("LTT9779b",det); m=v["mask"].copy(); w=np.nansum(v["flux"],0); w/=np.median(w); print(det,"white around 856:",((w[853:861]-np.median(w[840:870]))*1e6).round().astype(int),"bins masking 856/857:",m[:,856].sum(),m[:,857].sum(),"of",len(m))
for n,add in (("as is",()),("856-857 out in every bin",(856,857)),("856-857 kept in every bin",None)):
    k=m.copy()
    if add is None: k[:,856:858]=False
    else: k[:,list(add)]=True
    d,e,*_=L.fit_all(v["time"],v["flux"],v["err"],k,v["orbit"],v["ld"],steps=v["steps"]); print(f"  {n:26s}",line(score("LTT9779b",det,v["lo"],v["hi"],d,e)))
