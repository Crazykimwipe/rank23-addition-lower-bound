"""Integer-matrix Koszul rank certificates for tensor boxes, computed with modular row elimination."""
from itertools import combinations
from math import comb,ceil
from random import Random
import json
import numpy as np
from coordinate import HERE,TRI,dense_bases,points,box_rank


def generate(mask,face,dim,p,seed,prime):
    dims=dense_bases(mask)
    h,j,k=face,(face+1)%3,(face+2)%3
    proj=Random(seed)
    vectors={a:[proj.randrange(prime) for _ in range(dim)] for a in dims[h]}
    small=list(combinations(range(dim),p));large=list(combinations(range(dim),p+1))
    index={t:i for i,t in enumerate(large)}
    matrix=np.zeros((len(large)*len(dims[k]),len(small)*len(dims[j])),dtype=np.int64)
    for z in points(mask):
        t=TRI[z]
        b,c=dims[j].index(t[j]),dims[k].index(t[k])
        for col,sub in enumerate(small):
            for s,value in enumerate(vectors[t[h]]):
                if not value or s in sub:continue
                u=tuple(sorted((*sub,s)))
                sign=(-1)**sum(v<s for v in sub)
                matrix[index[u]*len(dims[k])+c,col*len(dims[j])+b]+=sign*value
    return matrix%prime


def rank(a,prime):
    a=a.copy();r=0
    for j in range(a.shape[1]):
        ix=np.flatnonzero(a[r:,j])
        if not len(ix):continue
        k=r+ix[0];a[[k,r]]=a[[r,k]]
        a[r]=a[r]*pow(int(a[r,j]),-1,prime)%prime
        if r+1<len(a):a[r+1:]=(a[r+1:]-a[r+1:,j,None]*a[r])%prime
        r+=1
        if r==len(a):break
    return r


def certify(mask,minimum,iterations=6):
    best=box_rank(mask);record=None
    for h,dims in enumerate(dense_bases(mask)):
        for dim in range(3,min(9,len(dims))+1,2):
            p=dim//2;unit=comb(dim-1,p)
            max_rank=min(comb(dim,p)*len(dense_bases(mask)[(h+1)%3]),comb(dim,p+1)*len(dense_bases(mask)[(h+2)%3]))
            if ceil(max_rank/unit)<=best:continue
            for seed in range(iterations):
                prime=101
                a=generate(mask,h,dim,p,seed,prime)
                r=rank(a,prime)
                if ceil(r/unit)>best:
                    best=ceil(r/unit)
                    record=dict(mask=mask,face=h,projected_dim=dim,wedge_degree=p,random_seed=seed,prime=prime,
                                shape=a.shape,rank=r,simple_rank=unit,certified=best)
                if best>=minimum: return best,record
    return best,record


if __name__=="__main__":
    from coordinate import count_shapes
    examples={}
    for s in ((6,6,6),(6,6,9)):
        test=count_shapes(s)["open_orbits"][0]
        for mask in sorted(test["blocks"],key=int.bit_count,reverse=True)[:1]:
            b,rec=certify(mask,box_rank(mask)+1,8)
            print(s,mask,b,rec,flush=True);examples[str(s)]=rec
    (HERE/"koszul-control.json").write_text(json.dumps(examples,indent=2)+"\n")
