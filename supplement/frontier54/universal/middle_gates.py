"""All assignments of cells and boundary wires to a centroid addition."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"lower-bound"))
from tree_bound import symmetries

def subsets(x):
    y=x
    while y:
        yield y
        y=(y-1)&x

def main():
    lbs={(s,m):l for s,m,l in (map(int,line.split()) for line in (HERE/"marked-restrictions.txt").read_text().splitlines())}
    group=symmetries()
    seen=set();survive=[];hist=Counter();allcount=0
    for a in range(1,512):
        if a.bit_count()>5:continue
        for b in subsets(511^a):
            c=511^a^b
            if a>=b or b.bit_count()>5 or c.bit_count()>4:continue
            for x in subsets(a):
                for y in subsets(b):
                    key=(a,b,x,y)
                    if key in seen:continue
                    orbit=set()
                    for g in group:
                        a1,b1,x1,y1=g[a],g[b],g[x],g[y]
                        orbit.add((a1,b1,x1,y1) if a1<b1 else (b1,a1,y1,x1))
                    seen.update(orbit)
                    low=[lbs[a,x],lbs[b,y],lbs[c,0]]
                    # Each arm spans a subspace; the other arms must contribute the quotient rank.
                    up=[23-lbs[511^a,0],23-lbs[511^b,0],23-lbs[a|b,x^y]]
                    # For each restriction, the center wire in its own arm vanishes.
                    cap=[hi-lo for hi,lo in zip(up,low)]
                    allcount+=len(orbit)
                    ok=sum(low)<=23 and sum(up)>=23 and min(cap)>=0
                    if ok:survive.append((*key,*low,*up,len(orbit)))
                    hist[ok]+=len(orbit)
    (HERE/"middle-cases.txt").write_text("".join(" ".join(map(str,r))+"\n" for r in survive),encoding="ascii")
    print(allcount,len(seen),len(survive),hist,flush=True)
    print(Counter((r[0].bit_count()-1,r[1].bit_count()-1,(511^r[0]^r[1]).bit_count()) for r in survive))
if __name__=="__main__":main()
