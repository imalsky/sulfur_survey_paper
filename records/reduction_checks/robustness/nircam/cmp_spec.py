import pandas as pd, numpy as np
R="/home/imalsky/VULCAN_Project/vulcan-retrieval/data/survey"; D="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions"
m={"WASP-39b":"w39b","HD209458b":"hd209b","HD189733b":"hd189b","WASP-80b":"wasp80b","WASP-107b":"w107b","GJ3470b":"gj3470b"}
for T in ["WASP-39b_F322W2","HD209458b_F322W2","HD209458b_F444W","HD189733b_F322W2","HD189733b_F444W","WASP-80b_F322W2","WASP-80b_F444W","WASP-107b_F322W2","WASP-107b_F444W","GJ3470b_F322W2","GJ3470b_F444W"]:
    p,f=T.split("_"); fn=f"{f}_NRCALONG_R100.csv"
    try:
        a=pd.read_csv(f"{D}/{T}/spectrum/{fn}"); b=pd.read_csv(f"{R}/{m[p]}/{fn}")
        print(T, "shapes",a.shape,b.shape, "identical" if a.shape==b.shape and np.allclose(a.select_dtypes('number').to_numpy(),b.select_dtypes('number').to_numpy(),rtol=1e-9,atol=0) else "DIFFERENT")
    except Exception as e: print(T,"ERR",repr(e)[:100])
print("--- overlap compare")
for T in ["WASP-39b_F322W2","HD209458b_F322W2","HD209458b_F444W","HD189733b_F322W2","HD189733b_F444W","WASP-80b_F322W2","WASP-80b_F444W","WASP-107b_F322W2","WASP-107b_F444W","GJ3470b_F322W2","GJ3470b_F444W"]:
    p,f=T.split("_"); fn=f"{f}_NRCALONG_R100.csv"
    a=pd.read_csv(f"{D}/{T}/spectrum/{fn}"); b=pd.read_csv(f"{R}/{m[p]}/{fn}")
    ka=np.round(a.wave_low,4); kb=np.round(b.wave_low,4)
    com=np.isin(ka,kb)
    aa=a[com].set_index(ka[com]); bb=b[np.isin(kb,ka)].set_index(kb[np.isin(kb,ka)])
    dd=(aa["rp/rs"]-bb["rp/rs"]); de=(aa["rp/rs_err_hih"]-bb["rp/rs_err_hih"])
    print(T,"common",com.sum(),"of",len(a),len(b),"max |d rp/rs|",float(np.abs(dd).max()) if len(dd) else None,"max |d err|",float(np.abs(de).max()) if len(de) else None, "retrieval wave range",round(b.wave_low.min(),3),round(b.wave_hig.max(),3),"ours",round(a.wave_low.min(),3),round(a.wave_hig.max(),3))
