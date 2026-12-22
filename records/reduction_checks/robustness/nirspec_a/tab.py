import pandas as pd, numpy as np
pd.set_option('display.width',250,'display.max_colwidth',200,'display.max_columns',40)
H='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a/results/'
m=pd.read_csv(H+'all_alternatives.csv'); s=pd.read_csv(H+'summary_verdicts.csv')
print(s[['planet','det','rejected_list','rejected_shape','core_verdict','core_shape_fail_list','shape_verdict']].to_string())
for (p,d),g in m.groupby(['planet','det'],sort=False):
    g=g.set_index('alternative')
    adm=g[g.rejected.eq(False)]
    c=adm[adm.core]; f=adm[adm.core.eq(False)]
    cw=c.shape_max.idxmax(); fw=f.shape_max.idxmax()
    print(f"{p} {d} err{g.med_err_ppm.iloc[0]:.0f}ppm | core worst {cw} {c.loc[cw,'shape_max']:.2f} ({c.loc[cw,'shape_driver']}) tiltppm | flex worst {fw} {f.loc[fw,'shape_max']:.2f} ({f.loc[fw,'shape_driver']}) | err: quad {g.loc['base_quadratic','err_change']:+.2f} ramp {g.loc['base_linear_ramp','err_change']:+.2f} flat {g.loc['base_flat','err_change']:+.2f} prior {g.loc['ld_prior0.1','err_change']:+.2f} free {g.loc['ld_free01','err_change']:+.2f} trimE {g.loc['trim_end_1800s','err_change']:+.2f} trimS3600 {g.loc['trim_start_3600s','err_change']:+.2f} core max {c.err_change.abs().max():.3f}")
