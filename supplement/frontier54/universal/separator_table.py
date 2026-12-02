"""Pin Tomar's quotient bounds for a coordinate block modulo one marked wire."""
from pathlib import Path
import hashlib,json,struct,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"lower-bound"))
from extract_terminal_ranks import BIN_SHA,ZST_SHA,decompress,rref_key

def main():
    requested={}
    keys=[]
    for subset in range(512):
        out=[1<<i for i in range(9) if not (subset>>i)&1]
        mark=subset
        while True:
            key=rref_key(out+[mark]); requested[key]=None
            keys.append((subset,mark,key))
            if not mark:break
            mark=(mark-1)&subset
    comp=(HERE.parent/"lower-bound/tomar-quotient-ranks.zst").read_bytes()
    assert hashlib.sha256(comp).hexdigest()==ZST_SHA
    raw=decompress(comp)
    assert hashlib.sha256(raw).hexdigest()==BIN_SHA
    for hi,lo,lb in struct.iter_unpack("<QQb7x",raw):
        k=hi<<64|lo
        if k in requested: requested[k]=lb
    requested[0]=23;requested[rref_key([1<<i for i in range(9)])]=0
    assert all(v is not None for v in requested.values())
    (HERE/"marked-restrictions.txt").write_text("".join(f"{a} {w} {requested[k]}\n" for a,w,k in keys),encoding="ascii")
    print(len(keys),len(requested))

if __name__=="__main__":main()
