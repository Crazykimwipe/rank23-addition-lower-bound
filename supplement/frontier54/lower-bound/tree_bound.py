"""Enumerate read-once eight-gate faces of length-23 matrix multiplication over F2.

Under the read-once restriction each available wire has at most one use as
an operand of a later addition. Feeding any number of products is free. The
17 forms are the edges of a tree with nine input leaves and a parity leaf. Integer
weights count products selecting each edge. Terminal restriction ranks and
all 511 contractions are necessary for the weights.
"""
from collections import Counter
from functools import lru_cache
from itertools import permutations
import json
from math import prod
from pathlib import Path

HERE=Path(__file__).resolve().parent
D=9
ROOT=1<<D
ALL=ROOT-1


def matrix_rank(m):
    piv={}
    for i in range(3):
        v=(m>>(3*i))&7
        while v:
            key=v.bit_length()
            if key not in piv:
                piv[key]=v
                break
            v^=piv[key]
    return len(piv)


def symmetries():
    maps=set()
    for rows in permutations(range(3)):
        for cols in permutations(range(3)):
            for transpose in range(2):
                pm=tuple(3*cols[j]+rows[i] if transpose else 3*rows[i]+cols[j]
                         for i in range(3) for j in range(3))
                maps.add(tuple(sum(((s>>i)&1)<<pm[i] for i in range(9)) for s in range(512)))
    return maps


def tree_enumerator(caps):
    @lru_cache(maxsize=None)
    def subtrees(s):
        if caps[s]<0:
            return []
        if not s & (s-1):
            return [(s,)]
        trees=[]
        a=(s-1)&s
        while a:
            b=s^a
            if a<b:
                for left in subtrees(a):
                    for right in subtrees(b):
                        trees.append(tuple(sorted((*left,*right,s))))
            a=(a-1)&s
        return trees
    return subtrees(ALL)


def row_masks(wires,terminal_bounds):
    # For each mask of allowed edge labels, take the strongest lower bound.
    lower=Counter()
    for q in range(1,1024):
        selected=sum(1<<i for i,s in enumerate(wires) if q&s and q&(1023^s))
        lower[selected]=max(lower[selected],terminal_bounds[q])
    for x in range(1,512):
        selected=sum(1<<i for i,s in enumerate(wires) if (x&s).bit_count()&1)
        lower[selected]=max(lower[selected],3*matrix_rank(x))
    return lower


def feasible(wires,caps,lower):
    start=[caps[x] for x in wires]
    missing=sum(start)-23
    if missing < 0:
        return None,"capacity"
    slack={}
    for subset,bound in lower.items():
        available=sum(v for i,v in enumerate(start) if subset>>i&1)
        spare=available-bound
        if spare<0:
            return None,"capacity"
        if spare<missing:
            slack[subset]=spare
    # A single exclusion has a small deficit, usually four or less. The cap
    # on each subset bounds the deficit within it at every intermediate step.
    subsets=list(slack)
    remain=[slack[k] for k in subsets]
    members=[[j for j,S in enumerate(subsets) if S>>i&1] for i in range(len(wires))]
    order=sorted(range(len(wires)),key=lambda i:(min((remain[j] for j in members[i]),default=23),-len(members[i])))
    maxleft=[0]*(len(wires)+1)
    for i in range(len(wires)-1,-1,-1):
        maxleft[i]=maxleft[i+1]+start[order[i]]
    weights=start[:]
    def visit(at,left):
        if not left:
            return tuple(weights)
        if at==len(wires) or left>maxleft[at]:
            return None
        i=order[at]; memberships=members[i]
        high=min(left,start[i],min((remain[j] for j in memberships),default=23))
        low=max(0,left-maxleft[at+1])
        for n in range(low,high+1):
            weights[i]=start[i]-n
            for j in memberships:
                remain[j]-=n
            got=visit(at+1,left-n)
            if got is not None:
                return got
            for j in memberships:
                remain[j]+=n
        weights[i]=start[i]
        return None
    return visit(0,missing),"dfs"


def main():
    table=json.loads((HERE/"terminal-ranks.json").read_text())["terminal_restriction_lower_bounds"]
    point_cap=2
    caps=[min(point_cap,23-table[s]-table[1023^s]) for s in range(512)]
    label_trees=tree_enumerator(caps)
    actions=symmetries()
    seen=set();status=Counter();examples=[];classified=0
    for wires in label_trees:
        if wires in seen:
            continue
        orbit={tuple(sorted(g[s] for s in wires)) for g in actions}
        seen.update(orbit)
        bounds=row_masks(wires,table)
        witness,kind=feasible(wires,caps,bounds)
        stage=kind if witness is None else "survives"
        status[stage]+=len(orbit)
        if witness is not None:
            examples.append({"wires":wires,"weights":witness,"orbit":len(orbit)})
        classified+=1
    assert len(seen)==len(label_trees)
    out={"scope":"each wire feeds at most one later addition; use in products is unrestricted",
         "all_rooted_leaf_labeled_binary_trees":prod(range(1,16,2)),
         "pass_edge_cut_tests":len(label_trees),"symmetry_group_order":len(actions),
         "orbit_representatives_checked":classified,"labeled_test_outcomes":status,
         "surviving_orbit_weights":examples}
    (HERE/"tree-results.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
    print({k:v for k,v in out.items() if k!="surviving_orbit_weights"})
    print("surviving representatives",len(examples))


if __name__=="__main__":
    main()
