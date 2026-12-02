"""Check substitution flags with formal polynomial coefficients, and all two-face cases directly."""
from collections import Counter
from itertools import product
import json
from coordinate import HERE,TRI,points,box_rank,sparse_rank,FULL,mask_side


def tensor_polynomial(mask,coordinates,substituted):
    res=Counter()
    for t in points(mask):
        source=TRI[t]
        if any(a!=b and a not in substituted[i] for i,(a,b) in enumerate(zip(source,coordinates))):continue
        term=tuple((i,a,b) for i,(a,b) in enumerate(zip(source,coordinates)) if a in substituted[i])
        res[term]+=1
    return res


def audit_flag(cert):
    t=cert["mask"];past=[set(),set(),set()]
    for k,g in zip(cert["order"],cert["protected_pivots"]):
        e=list(points(cert["eliminated"][k]))
        assert sorted(map(int,g))==e
        for i in e:
            for j in e:
                coord=[0,0,0];coord[k]=i
                coord[(k+1)%3],coord[(k+2)%3]=g[str(j)]
                assert tensor_polynomial(t,coord,past)==({():1} if i==j else {})
        past[k].update(e)
    anchor={TRI[u] for u in points(cert["anchor"])}
    final=[list(points(v)) for v in cert["final"]]
    for pos in product(*final):
        assert tensor_polynomial(t,pos,past)==({():1} if pos in anchor else {})
    # Verify the surviving anchor contains all entries of a complete m by n by p product.
    a={q[0]//3 for q in anchor};b={q[0]%3 for q in anchor};c={q[1]%3 for q in anchor}
    assert anchor=={(3*i+j,3*j+k,3*k+i) for i,j,k in product(a,b,c)}
    fmt=tuple(sorted(map(len,(a,b,c))))
    assert { (2,2,2):7,(2,2,3):11,(2,3,3):15,(1,2,3):6,(1,2,2):4 }[fmt]==cert["anchor_rank"]
    assert cert["certified"]==sum(map(len,past))+cert["anchor_rank"]


def components():
    partitions=[(1,)]
    # Generate set partitions via restricted growth, independently of subset peeling.
    for j in range(1,9):
        nxt=[]
        for p in partitions:
            nxt.append((*p,1<<j))
            for k in range(len(p)):
                q=list(p);q[k]|=1<<j;nxt.append(tuple(q))
        partitions=nxt
    assert len(partitions)==21147
    return [p for p in partitions if len(p)>1 and sum(map(sparse_rank,p))<=23]


def main():
    raw=json.loads((HERE/"pair-refined.json").read_text())
    by_size={}
    for r in raw:
        if r["flag"]:
            audit_flag(r["flag"])
            by_size[r["core"].bit_count()]=r["core_lower"]
    triple=json.loads((HERE/"flag-results.json").read_text())
    for c in triple.values():audit_flag(c)
    from itertools import permutations
    from coordinate import equivalent
    improvements={}
    for r in raw:
        if not r["flag"]:continue
        key=tuple(tuple(sorted(s)) for s in r["parts"])
        for a,b,_ in equivalent(key):improvements[a,b]=r["improved_rank"]
    pp=[tuple(sorted(p)) for p in components()]
    allgroups=Counter(); openpairs=Counter()
    for a,b in product(pp,repeat=2):
        bound=sum(box_rank(mask_side(x,0)&mask_side(y,1)) for x,y in product(a,b))
        bound=max(bound,improvements.get((a,b),0))
        allgroups[bound]+=1
        if bound<=23:
            assert min(x.bit_count() for x in a)==min(x.bit_count() for x in b)==1
            assert len(a)==len(b)==2
            openpairs[bound]+=1
    report=dict(allowed_disconnected_partitions_per_face=len(pp),all_pairs=sum(allgroups.values()),
                universal_pair_bounds=dict(sorted(allgroups.items())),remaining_8_plus_1_pairs=dict(openpairs),
                symbolic_flag_checks=2+sum(r["flag"] is not None for r in raw))
    (HERE/"audit.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report,flush=True)


if __name__=="__main__":main()
