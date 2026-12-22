s=open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/present.py").read(); exec(s.split('        line="rows')[0].replace('((222,242),(242,262),(262,290),(290,320))','((242,320),)').split("        for v,rf")[0]+'''
        for v in ("W39","H12"):
            p,e=P[v]; q,er=P["H209"]; L=np.nanmean(VV[v][0][k][:,BG]); cs=CubicSpline(c,np.where(np.isfinite(q),q-er,0)); IN=(c>=12)&(c<=60)
            for tag,kf in (("k=0",0),("k=1",1)):
                b=min(((np.sum(((p-kf*e)-a*cs(c-z))[IN]**2),a,z) for z in np.arange(-.6,.6,.02) for a in [((p-kf*e)[IN]@cs(c-z)[IN])/(cs(c-z)[IN]@cs(c-z)[IN])])); r=(p-b[1]*cs(c-b[2]))/L*100
                print(v,tag,"rows 242-319 (star visit - a*H209)/L pct, cols 12-60 in 3s, shift %.2f:"%b[2],np.round([np.nanmean(r[i:i+3]) for i in range(12,60,3)],2))
            print("   blank sky e/L %                                                          :",np.round([np.nanmean(e[i:i+3])/L*100 for i in range(12,60,3)],2)); print("   star profile/L:",np.round([np.nanmean(p[i:i+3])/L for i in range(12,60,3)],2))
''')
