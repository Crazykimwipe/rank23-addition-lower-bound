"""Deduplicate the anchored search output by exact GL3 x GL3 and transpose images."""
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent


def mult(a,b):
    return np.bitwise_xor.reduce([
        (((a >> j) & 0o111) * ((b >> (3*j)) & 7)) for j in range(3)
    ],axis=0)


def actions():
    mats=np.arange(512,dtype=np.uint16)
    transverse=np.zeros(512,dtype=np.uint16)
    for i in range(3):
        for j in range(3):
            transverse |= ((mats >> (3*i+j)) & 1) << (3*j+i)
    x,y,z=mats & 7,(mats>>3) & 7,mats>>6
    units=mats[(x!=0)&(y!=0)&(z!=0)&(x!=y)&(x!=z)&(y!=z)&((x^y)!=z)]
    assert len(units)==168
    left=mult(units[:,None],mats[None,:])
    right=mult(mats[:,None],units[None,:]).T
    ordinary=right[:,left].reshape(-1,512)
    return np.concatenate((ordinary,ordinary[:,transverse]))


def reduce_sets(label):
    src=HERE/f"candidates-{label}.txt"
    options={tuple(sorted(map(int,line.split()))) for line in src.read_text().splitlines()}
    transforms=actions()
    representatives=[]
    while options:
        basis=min(options)
        representatives.append(basis)
        images=np.sort(transforms[:,basis],axis=1)
        # All representatives share one of the ten normalized initial pairs.
        # Only compare an image with a stored tuple if its smallest member matches.
        minima={r[0] for r in options}
        relevant=images[np.isin(images[:,0],tuple(minima))]
        for row in np.unique(relevant,axis=0).tolist():
            options.discard(tuple(row))
    text="".join(" ".join(map(str,row))+"\n" for row in representatives)
    (HERE/f"orbits-{label}.txt").write_text(text,encoding="utf-8")
    print(label,"orbits",len(representatives))


if __name__=="__main__":
    for word in sys.argv[1:] or ["nine","eight","seven","six"]:
        reduce_sets(word)
