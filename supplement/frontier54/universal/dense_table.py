"""Reindex all quotient subspaces by pivot pattern and the free RREF entries."""
from pathlib import Path
import sys,hashlib,json
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"lower-bound"))
from extract_terminal_ranks import BIN_SHA,ZST_SHA,decompress

def tables():
    start=[];look=np.zeros((512,512),dtype=np.uint32);total=0
    for m in range(512):
        start.append(total);shift=0
        for j in range(9):
            if not (m>>j)&1:continue
            within=[i for i in range(j) if not (m>>i)&1]
            for val in range(1<<j,2<<j):
                look[m,val]=sum(((val>>bit)&1)<<(shift+i) for i,bit in enumerate(within))
            shift+=len(within)
        total+=1<<shift
    assert total==8283458
    return np.array(start,dtype=np.uint32),look,total

def main():
    compressed=(HERE.parent/"lower-bound/tomar-quotient-ranks.zst").read_bytes()
    assert hashlib.sha256(compressed).hexdigest()==ZST_SHA
    data=decompress(compressed);assert hashlib.sha256(data).hexdigest()==BIN_SHA
    start,look,total=tables()
    dense=np.full(total,255,dtype=np.uint8)
    pivot=np.array([1<<(v.bit_length()-1) if v else 0 for v in range(512)],dtype=np.uint16)
    records=np.frombuffer(data,dtype=np.dtype([("hi","<u8"),("lo","<u8"),("lb","u1"),("pad","V7")]))
    for i in range(0,len(records),65536):
        r=records[i:i+65536]
        digits=[((r["lo"]>>(9*j))&511).astype(np.uint16) for j in range(7)]
        digits.extend([((r["lo"]>>63)|((r["hi"]&255)<<1)).astype(np.uint16),((r["hi"]>>8)&511).astype(np.uint16)])
        pattern=np.bitwise_or.reduce([pivot[v] for v in digits]);index=start[pattern].copy()
        for v in digits:index+=look[pattern,v]
        dense[index]=r["lb"]
    assert np.count_nonzero(dense==255)==1 and dense[-1]==255
    dense[0]=23;dense[-1]=0
    (HERE/"quotient-dense.bin").write_bytes(dense.tobytes())
    print(hashlib.sha256(dense.tobytes()).hexdigest())
if __name__=="__main__":main()
