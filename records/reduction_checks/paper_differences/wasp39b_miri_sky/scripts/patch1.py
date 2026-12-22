import sys
f=sys.argv[1]; s=open(f).read()
s=s.replace("""        s.ok=np.isfinite(med); s.centre=centre; b=s.background(med); d=np.where(s.ok,med-b,0.); s.w=np.zeros_like(d)""",
"""        s.ok=np.isfinite(med); s.centre=centre; b=s.background(med); d=med-b; s.w=np.zeros_like(d); y=np.arange(len(d))
        for c in range(30,43): g=np.isfinite(d[:,c]); d[:,c]=np.where(g,d[:,c],np.interp(y,y[g],d[g,c]))   # dead pixels of the profile along the dispersion, as both codes do
        d=np.nan_to_num(d)""")
open(f,'w').write(s)
