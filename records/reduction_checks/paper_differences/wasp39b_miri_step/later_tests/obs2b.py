"""Column profile of the blank-sky excess (star-shaped = persistence, broad = detector structure), rows 200-299, groups 20-98."""
src=open("obs2.py").read().split('print("rows  ')[0]; exec(src); G=[k for k in range(10) if e[k]>=20]
for a,b in ((222,242),(242,262),(262,300),(190,222)):
    z=o[:,G][:,:,a:b].mean((1,2)); z=z-z[:,BG].mean(1,keepdims=True); st=A[G][:,a-180:b-180].mean((0,1)); st=st-st[BG].mean(); print(a,b-1,"excess by column 28-44",np.round(z.mean(0)[28:45],1),"err",round(float((z.std(0,ddof=1)/10**.5)[28:45].mean()),2),"| star",np.round(st[28:45]).astype(int))
