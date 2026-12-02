"""Audit the doubled-point search by independent orbit-by-orbit one-point extension."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import struct

import numpy as np
from orbits import actions

HERE=Path(__file__).resolve().parent
LABELS=["zero","one","two","three","four","five","six","seven","eight","nine","ten"]


def basis(rows):
    rows=list(rows)
    offset=0
    for col in range(8,-1,-1):
        pivot=next((j for j in range(offset,len(rows)) if rows[j] & (1<<col)),None)
        if pivot is None:continue
        rows[pivot],rows[offset]=rows[offset],rows[pivot]
        p=rows[offset]
        for j in range(len(rows)):
            if j!=offset and rows[j]&(1<<col):rows[j]^=p
        offset+=1
    return tuple(rows[:offset])


def extend_basis(b,x):
    for r in b:
        if x & (1<<(r.bit_length()-1)):x^=r
    if x==0:return b
    pivot=1<<(x.bit_length()-1)
    reduced=tuple(r^x if r&pivot else r for r in b)
    return tuple(sorted((*reduced,x),reverse=True))


def main():
    blob=(HERE/"double-spans.bin").read_bytes()
    assert hashlib.sha256(blob).hexdigest()=="a2ad35b0d7740e45e83e0074bb19f0df223843dd10c04b95305433f5d01113df"
    bounds={}
    for low,high,lb in struct.iter_unpack("<QBB",blob):
        key=(high<<64)|low
        rows=[]
        while key:rows.append(key&511);key>>=9
        bounds[tuple(rows)]=lb
    bounds[tuple(1<<i for i in range(8,-1,-1))]=0
    assert len(bounds)==274352
    adjacent=[set() for _ in range(512)]
    for a in range(1,512):
        for b in range(1,a):
            if bounds.get(basis((a,b)),24)<=19:
                adjacent[a].add(b);adjacent[b].add(a)
    assert sum(map(len,adjacent))==2*32928
    group=actions()
    random=np.random.default_rng(1729)
    salts=random.integers(0,np.iinfo(np.uint64).max,512,dtype=np.uint64)
    prev=[(1,),(17,),(273,)]
    audit=[]
    for k in range(2,11):
        extensions=set()
        for rep in prev:
            targets=set.intersection(*(adjacent[v] for v in rep)).difference(rep)
            subspaces=[((),0)]
            for x in rep:
                subspaces += [(extend_basis(b,x),n+1) for b,n in subspaces]
            subspaces=[(b,n) for b,n in subspaces if n>=2]
            for x in targets:
                if all(bounds.get(extend_basis(b,x),24)<=23-2*(n+1) for b,n in subspaces):
                    extensions.add(tuple(sorted((*rep,x))))
        initial=len(extensions)
        hashes=sorted({int(np.bitwise_xor.reduce(salts[list(s)])) for s in extensions})
        hashes=np.array(hashes,dtype=np.uint64)
        pending=set(extensions)
        if k==2:
            listed=[]
        elif k<10:
            listed=[tuple(map(int,row.split())) for row in (HERE/f"orbits-{LABELS[k]}.txt").read_text().splitlines()]
        else:
            listed=[]
        consumed=[]
        while pending:
            if k==2:
                seed=min(pending)
                listed.append(seed)
            else:
                assert len(consumed)<len(listed),("uncovered extension",min(pending))
                seed=listed[len(consumed)]
            images=group[:,seed]
            keys=np.bitwise_xor.reduce(salts[images],axis=1)
            ix=np.minimum(np.searchsorted(hashes,keys),len(hashes)-1)
            selected=images[hashes[ix]==keys]
            orbit={tuple(row) for row in np.unique(np.sort(selected,axis=1),axis=0).tolist()}
            hit=orbit & pending
            assert hit,("listed orbit repeated or missing from all parents",seed)
            pending-=hit
            consumed.append(len(hit))
        assert len(consumed)==len(listed)
        audit.append({"doubled_points":k,"previous_orbits":len(prev),"distinct_labeled_extensions":initial,
                      "next_orbits":len(listed),"all_extensions_matched_by_exact_tuples":True})
        prev=listed
        print(k,initial,len(listed),flush=True)
    assert [row["next_orbits"] for row in audit]==[10,35,97,156,200,238,210,88,0]
    (HERE/"orbit-audit.json").write_text(json.dumps(audit,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":main()
