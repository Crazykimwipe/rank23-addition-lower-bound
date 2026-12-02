"""Enumerate coordinate partitions and separated tensor boxes. All ranks below are lower bounds."""
from collections import Counter
from functools import cache
from itertools import combinations, product, permutations
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
FULL=(1<<9)-1
TRI=[(3*i+j,3*j+k,3*k+i) for i,j,k in product(range(3),repeat=3)]
GROUPS=[[sum(1<<n for n,t in enumerate(TRI) if t[s]==x) for x in range(9)] for s in range(3)]


def points(b):
    while b:
        l=b&-b;yield l.bit_length()-1;b^=l


@cache
def sparse_rank(s):
    if not s:return 0
    rows=[s&(7<<(3*i)) for i in range(3)]
    cols=[s&(73<<i) for i in range(3)]
    leaf=next((q for q in rows+cols if q.bit_count()==1),None)
    if leaf:return 3+sparse_rank(s^leaf)
    e=s.bit_count()
    if e==4:return 11
    if e==6:return 15
    # For two missing cells in different rows and columns, peel a row of degree 2
    # by three output substitutions. The two remaining rows form a rectangle with one leaf.
    out=max([15]+[3+sparse_rank(s^q) for q in rows+cols if q])
    if e==9:out=max(19,out)
    return out


def partitions(unused):
    if not unused:yield ();return
    m=unused&-unused;q=unused
    while q:
        if q&m:
            for rest in partitions(unused^q):yield (q,*rest)
        q=(q-1)&unused


def mask_side(s,sl):
    return sum(GROUPS[sl][n] for n in points(s))


def dense_bases(mask):
    return [[v for v,g in enumerate(groups) if g&mask] for groups in GROUPS]


@cache
def box_rank(mask):
    if not mask:return 0
    groups=[[g&mask for g in gs if g&mask] for gs in GROUPS]
    # Substitution leaving a chosen slice: its nonzero submatrix is an identity
    # scaled by that coordinate, independent of the other same-mode slices.
    lb=max(len(gs)-1+max(q.bit_count() for q in gs) for gs in groups)
    if lb==mask.bit_count():return lb
    # Eliminate a group of independent basis slices of mode k fully supported
    # on variables removed from mode h, then set those variables to zero.
    for k in range(3):
        for piv in groups[k]:
            for h in range(3):
                if k==h:continue
                delete=0
                for g in groups[h]:
                    if g&piv:delete|=g
                if delete==mask:continue
                independent=sum(not (v&~delete) for v in groups[k])
                lb=max(lb,independent+box_rank(mask^delete))
    # A box with one unrestricted mode is the sparse matrix times a dense matrix
    # whenever its triangles are exactly all triples of the chosen coordinate cells.
    for k in range(3):
        s=sum(1<<i for i,g in enumerate(GROUPS[k]) if mask&g)
        if mask_side(s,k)==mask:lb=max(lb,sparse_rank(s))
    return lb


def relabel_partition(part,maps):
    return tuple(sorted(sum(1<<maps[i] for i in points(group)) for group in part))


def equivalent(p):
    for a,b,c in product(permutations(range(3)),repeat=3):
        edge=[[3*r[i//3]+s[i%3] for i in range(9)] for r,s in ((a,b),(b,c),(c,a))]
        yield tuple(relabel_partition(v,w) for v,w in zip(p,edge))


def count_shapes(shape):
    single=tuple((FULL,) for _ in range(1))
    holes=tuple(tuple(sorted((FULL^((1<<i)|(1<<j)),1<<i,1<<j))) for i,j in combinations(range(9),2) if i//3!=j//3 and i%3!=j%3)
    parts=tuple(sorted(tuple(sorted(q)) for q in partitions(FULL) if len(q)>=2 and sum(map(sparse_rank,q))<=23))
    spaces=[single if x==9 else holes if x==6 else parts for x in shape]
    allcases=set(product(*spaces));distribution=Counter();opens=[]
    while allcases:
        one=min(allcases);orb=set(equivalent(one));same=allcases&orb;allcases.difference_update(same)
        hit=[tuple(mask_side(s,i) for s in p) for i,p in enumerate(one)]
        blocks=tuple(a&b&c for a,b,c in product(*hit) if a&b&c)
        value=sum(map(box_rank,blocks))
        distribution[value]+=len(same)
        if value<=23:opens.append(dict(parts=one,rank=value,size=len(same),blocks=blocks))
    return dict(rank_distribution=dict(sorted(distribution.items())),open_orbits=opens)


def main():
    by_size={}
    for n in range(1,10):
        by_size[n]=dict(sorted(Counter(sparse_rank(s) for s in range(1,512) if s.bit_count()==n).items()))
    separated=[p for p in partitions(FULL) if len(p)>1 and sum(map(sparse_rank,p))<=23]
    count=Counter(tuple(sorted(q.bit_count() for q in p)) for p in separated)
    out=dict(rank_bounds_by_size=by_size,partitions=21147,disconnected_allowed={str(k):v for k,v in sorted(count.items())})
    for shape in ((6,6,9),(6,6,6),(6,6,7),(6,7,7),(7,7,7),(7,7,9)):
        out[str(shape)]=count_shapes(shape)
        print(shape,out[str(shape)]["rank_distribution"],len(out[str(shape)]["open_orbits"]),flush=True)
    (HERE/"coordinate.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    main()
