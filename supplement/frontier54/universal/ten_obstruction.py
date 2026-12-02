"""Short flattening certificates for the remaining four-double, ten-gate profiles."""
from itertools import combinations
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent

def span(rows):
    space={0}
    for v in rows:
        if v not in space:space.update([u^v for u in space])
    return space

def restrictions(terms,hs):
    signatures=[sum((((u&h).bit_count()&1)<<i) for i,h in enumerate(hs)) for u in terms]
    active=sum(bool(s) for s in signatures)
    ans=[{} for _ in range(2)]
    for side in range(2):
        rows=[0]*9
        for n,h in enumerate(hs):
            for i in range(3):
                for j in range(3):
                    if h>>(3*i+j)&1:
                        for k in range(3):
                            b,w=3*j+k,3*k+i
                            if side:b,w=w,b
                            rows[b]|=1<<(9*n+w)
        rowspace=span(rows)
        rank=len(rowspace).bit_length()-1
        assert active>=rank
        if active!=rank:continue
        cols=[sum(((v>>j)&1)<<i for i,v in enumerate(rows)) for j in range(9*len(hs))]
        cs=span(cols)-{0}
        for s in set(signatures)-{0}:
            other={v for v in range(1,512) if sum((v<<(9*i)) for i in range(len(hs)) if (s>>i)&1) in rowspace}
            for pos,values in ((side,cs),(1-side,other)):
                ans[pos][s]=ans[pos].get(s,values)&values
    return signatures,ans

def candidates():
    import numpy as np
    groups=[]
    for d in (1,2,3):
        for piv in combinations(range(9),d):
            free=[(i,j) for i,x in enumerate(piv) for j in range(x) if j not in piv]
            seq=np.arange(1<<len(free),dtype=np.uint32)
            rows=np.zeros((len(seq),3),dtype=np.uint16)
            for i,x in enumerate(piv):rows[:,i]=1<<x
            for bit,(i,j) in enumerate(free):rows[:,i]|=(((seq>>bit)&1)<<j).astype(np.uint16)
            groups.append(rows)
    spaces=np.concatenate(groups)
    assert len(spaces)==511+43435+788035
    return spaces

def find_certificate(terms,spaces):
    import numpy as np
    masks=np.array([sum(((v&h).bit_count()%2)<<t for t,v in enumerate(terms)) for h in range(512)],dtype=np.uint32)
    used=np.bitwise_or.reduce(masks[spaces],axis=1)
    bits=np.array([i.bit_count() for i in range(256)],dtype=np.uint8)
    weight=sum(bits[(used>>s)&255] for s in (0,8,16))
    remaining=[[set(range(1,512)) for t in terms] for side in range(2)]
    reasons=[[[] for t in terms] for side in range(2)]
    for raw in spaces[weight<=9]:
        hs=[int(h) for h in raw if h];sig,res=restrictions(terms,hs)
        for side in range(2):
            for t,s in enumerate(sig):
                if s not in res[side]:continue
                a=remaining[side][t]&res[side][s]
                if a!=remaining[side][t]:
                    reasons[side][t].append(hs);remaining[side][t]=a
                    if not a:return {"terms":terms,"face":"VW"[side],"term":t,"restrictions":reasons[side][t]}
    raise ValueError("No contradiction found")

def verify(record):
    pos="VW".index(record["face"]);t=record["term"];allowed=set(range(1,512))
    for hs in record["restrictions"]:
        assert len(span(hs))==1<<len(hs)
        sig,sets=restrictions(record["terms"],hs)
        allowed&=sets[pos][sig[t]]
    assert not allowed

def main():
    import sys
    filename=HERE/"ten-four-obstructions.json"
    data=[]
    for line in (HERE/"ten-profiles-four.txt").read_text().splitlines():
        d,e=line.split("|");double=list(map(int,d.split()))[1:]
        terms=[a for a in double for _ in range(2)]+list(map(int,e.split()))
        assert len(terms)==23;data.append(terms)
    if "--find" in sys.argv:
        spaces=candidates();cert=[find_certificate(terms,spaces) for terms in data]
        filename.write_text(json.dumps(cert,indent=2)+"\n")
    cert=json.loads(filename.read_bytes())
    assert [r["terms"] for r in cert]==data and len(data)==8
    for record in cert:verify(record)
    print("8 flattened contradictions verified", [len(r["restrictions"]) for r in cert])
if __name__=="__main__":main()
