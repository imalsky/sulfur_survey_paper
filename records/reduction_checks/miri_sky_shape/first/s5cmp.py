import glob,re,numpy as np,csv,sys
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; T="data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/Stage5_sci/"; import json; lin=json.load(open(B+"lin.json"))
def rd(d):
    o={}
    for f in glob.glob(d+"chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        k=int(re.search(r"ch(\d+)",f.split("/")[-1])[1]); r=list(csv.DictReader(open(f))); q=[x for x in r if x[list(r[0])[0]].startswith("rp")][0]; v=[float(x) for x in list(q.values())[1:] if x not in("",None)]; o[k]=v
    return o
p=rd("/home/imalsky/VULCAN_Project/sulfur_survey_paper/"+T); f0=glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/"+T+"chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv")[0]; print(open(f0).read()[:300])
nm=list(lin)[:20]
for a in sys.argv[1:]:
    q=rd(B+a+"/"+T); print(a,"channels",len(q)); D=[]
    for k in range(20): d=(q[k][0]**2-p[k][0]**2)*1e6 if k in q else np.nan; D.append(d); print("%s MCMC %+5.0f  linear %+5.0f"%(nm[k],d,lin[nm[k]][a]-lin[nm[k]]["a"]),"(production has the old row mask here)" if k==7 else "")
    D=np.array(D); print("1 um means",[round(float(np.nanmean(np.where(np.arange(20)==7,np.nan,D)[4*i:4*i+4]))) for i in range(5)])
