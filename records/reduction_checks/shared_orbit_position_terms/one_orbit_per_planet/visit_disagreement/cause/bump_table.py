import glob,re,sys
T={"WASP-107b":82.6,"HAT-P-12b":70.2}
for f in sorted(glob.glob(sys.argv[1]+"/bump_*.log")):
    p=f.split("/")[-1][5:14]; r=[]
    for l in open(f):
        m=re.match(r"(\d+) ([-+.\d]+) drop ([-\d.]+) leftover ([-\d.]+) T14 (\d+) heights (.*)",l)
        if m: r.append((int(m[1]),float(m[2]),float(m[3]),float(m[4]),int(m[5]),m[6]))
    print(f.split("/")[-1])
    for w in (10,20):
        a=[x for x in r if x[0]==w]; o=sorted([x for x in a if abs(x[1])>T[p]+w],key=lambda x:-x[2]); i=sorted([x for x in a if abs(x[1])<=T[p]+w],key=lambda x:-x[2])
        print(f"  {w} min: in transit {len(i)} places, best drop {i[0][2]} at {i[0][1]} ({i[0][5]}); outside {len(o)} places, best {o[0][2]} at {o[0][1]} ({o[0][5]}), next {o[1][2]} {o[2][2]}")
