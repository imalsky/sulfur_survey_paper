import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib2 as L
V=L.setup("WASP-107b_SOSS","order1")
print(L.summ(L.bar(V,L.fit(V)))); df,_=L.fit2(V); print(L.summ(L.bar(V,df)))
