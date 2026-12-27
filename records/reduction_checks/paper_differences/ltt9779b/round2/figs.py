"""Read point positions off the paper's vector figures and write CSVs."""
import re, sys, numpy as np, csv
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src/"
def ticks(txt):
    """(x ticks, y ticks): lists of (page position, label value)."""
    X,Y=[],[]
    for m in re.finditer(r"([\d.]+) ([\d.]+) m\n([\d.]+) ([\d.]+) l\nB\n1 w\nq\n[^\n]*cm\nBT\n/F1 [\d.]+ Tf\n0 0 Td\n\[ \((.*?)\) ?\] TJ",txt):
        a,b,c,d=map(float,m.group(1,2,3,4)); s=m.group(5).replace("\\210\\222","-")
        try: v=float(s)
        except ValueError: continue
        (X if a==c else Y).append((a if a==c else b,v))
    return X,Y
def paths(txt):
    """Marker runs: list of (colour lines before, marker name, points)."""
    out=[]
    for blk in re.split(r"\nQ q ",txt):
        p=re.findall(r"1 0 0 1 (-?[\d.]+) (-?[\d.]+) cm /(M\d+) Do",blk)
        if p:
            xy=np.cumsum([[float(a),float(b)] for a,b,_ in p],0); out.append((re.findall(r"[\d.]+ [\d.]+ [\d.]+ rg",blk)[:1],p[0][2],xy))
    return out
if __name__=="__main__":
    for f in sys.argv[1:]:
        t=open(B+f"png/{f}.txt").read(); X,Y=ticks(t); print(f,"ticks",X[:6],Y[:8])
        for c,m,xy in paths(t): print("  ",c,m,len(xy),xy[0].round(2),xy[-1].round(2))
