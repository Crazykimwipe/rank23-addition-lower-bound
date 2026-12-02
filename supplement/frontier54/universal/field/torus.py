"""Verify spanning-forest scalar normalization and the eight torus conditions on an exact control."""
from fractions import Fraction
from functools import reduce
from itertools import product
from operator import mul
from pathlib import Path
from random import Random
import json
import sys

HERE=Path(__file__).resolve().parent


def normal(circuit,rng):
    n=9+len(circuit["gates"])
    # First conjugate every wire by an arbitrary nonzero rational scalar.
    weights=[Fraction(rng.choice((-1,1))*rng.randrange(1,10),rng.randrange(1,10)) for _ in range(n)]
    edges=[];where=[[] for _ in range(n)]
    leader=list(range(n))
    def find(x):
        while leader[x]!=x:leader[x]=leader[leader[x]];x=leader[x]
        return x
    chords=[]
    for gate in circuit["gates"]:
        v=gate["slot"]
        for p in ("left","right"):
            u=gate[p];w=Fraction(gate[p+"_sign"])*weights[v]/weights[u]
            edges.append((u,v,w))
            x,y=find(u),find(v)
            if x==y:chords.append((u,v,w));continue
            leader[x]=y;where[u].append((v,1/w));where[v].append((u,w))
    gauge={}
    for u in range(n):
        if u in gauge:continue
        gauge[u]=Fraction(1);work=[u]
        while work:
            x=work.pop()
            for y,w in where[x]:
                if y not in gauge:gauge[y]=gauge[x]*w;work.append(y)
    components=len(set(find(i) for i in range(n)))
    assert len(chords)==len(circuit["gates"])+components-9
    new=[tuple(Fraction(i==j) for j in range(9)) for i in range(9)]
    for h in range(len(circuit["gates"])):
        u,v,a=edges[2*h];w,vv,b=edges[2*h+1];assert v==vv==len(new)
        a*=gauge[v]/gauge[u];b*=gauge[v]/gauge[w]
        new.append(tuple(a*x+b*y for x,y in zip(new[u],new[w])))
    for u in range(n):
        for v,inv in where[u]:
            assert gauge[v]==gauge[u]*inv
    net=[gauge[i]*weights[i] for i in range(n)]
    rows=[new[o["slot"]] for o in circuit["outputs"]]
    factors=[Fraction(o["sign"],1)/net[o["slot"]] for o in circuit["outputs"]]
    return rows,factors,net[:9],dict(gates=len(circuit["gates"]),components=components,chords=len(chords))


def verify_diagonal(d):
    assert all(d.values())
    cubes=[]
    for i,j,k in product((1,2),repeat=3):
        cubes.append(d[i,j,k]*d[i,0,0]*d[0,j,0]*d[0,0,k]==d[i,j,0]*d[i,0,k]*d[0,j,k]*d[0,0,0])
    if not all(cubes):return False
    for i,j,k in product(range(3),repeat=3):
        a=d[i,j,0];b=d[0,j,k]/d[0,j,0];c=d[i,0,k]*d[0,0,0]/(d[i,0,0]*d[0,0,k])
        assert a*b*c==d[i,j,k]
    return True


def direction_control():
    earlier=HERE.parents[2]
    sys.path[:0]=[str(earlier),str(earlier/"addition-scout")]
    from record_flips import UNITS,bound,normalized
    from check_circuits import brent,solve
    seeds=(HERE.parents[1]/"construction"/"seeds.txt").read_text().splitlines()
    name,*values=next(row.split() for row in seeds if "82f2f91a2500a3a40fbb7a1aee254809fb84c047" in row)
    values=list(map(int,values))
    f=[tuple(values[k:k+9]) for k in range(0,len(values),9)]
    sides=[f[23*i:23*(i+1)] for i in range(3)]
    assert not any(brent(sides))
    results=[]
    for side in sides:
        t=frozenset(normalized(v) for v in side)
        n,g,_=solve(side,1)
        assert n==14 and g is None and len(t)==23 and UNITS<=t and bound(t)==15
        results.append(dict(distinct=23,axes=9,free_scalar_zero_helper_failed=True,signed_one_helper_failed=True))
    return dict(name=name,integer_tensor_coefficients_checked=729,faces=results)


def main():
    path=HERE.parents[2]/"addition-scout"/"published-cn122-certificate.json"
    cert=json.loads(path.read_text())["circuits"]
    rng=Random(20261202)
    allfaces=[normal(cert[k],rng) for k in ("U_input_9_to_23","V_input_9_to_23","W_factor_9_to_23_before_transposition")]
    forms,scalars,bases,stats=zip(*allfaces);lambdas=[reduce(mul,x) for x in zip(*scalars)]
    diagonal={};zero=0
    for x,y,z in product(range(9),repeat=3):
        v=sum(l*forms[0][t][x]*forms[1][t][y]*forms[2][t][z] for t,l in enumerate(lambdas))
        i,j=divmod(x,3);jj,k=divmod(y,3);kk,ii=divmod(z,3)
        if i==ii and k==kk and j==jj:
            assert v==1/(bases[0][x]*bases[1][y]*bases[2][z]);diagonal[i,j,k]=v
        else:assert v==0;zero+=1
    assert verify_diagonal(diagonal)
    changed=diagonal.copy();changed[1,1,1]*=2
    assert not verify_diagonal(changed)
    out=dict(control="published cn122 after rational wire scalings",faces=stats,
             nonzero_diagonal=len(diagonal),off_diagonal_zero=zero,quartics=8,
             independently_reconstructed_diagonal=27,corrupted_diagonal_rejected=True,
             all_axes_control=direction_control())
    (HERE/"torus-control.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out,flush=True)

if __name__=="__main__":main()
