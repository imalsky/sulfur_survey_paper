# atmosphere: model variance in R=100 bins (kept by a binned forward model) and share of shared pattern
import numpy as np
from tm import cols
from exc import hp
w=np.load("d_HD189733b_F322W2.npz")['w']; A=np.load("m_HD189733b_T1100_P0.003.npz"); B=np.load("m_HD209458b_T1100_P0.003.npz")
a=hp(cols(A['nu'],A['d'],w,1.7),41)*.59/.02423*100; b=hp(cols(B['nu'],B['d'],w,1.7),41)*.56/.01457*100
print("model-fit atmosphere var %^2",a.var(),b.var(),"cov",np.mean(a*b)); print("columns per R=100 bin",[round(l/100/(w[1]-w[0])) for l in (2.5,3.2,4.0)])
