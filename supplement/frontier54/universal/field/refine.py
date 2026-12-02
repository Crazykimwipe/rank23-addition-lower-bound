"""Refine all two-disconnected-face boxes; report partial results after each core."""
import json
from coordinate import HERE,box_rank
from flags import certify


def main():
    src=json.loads((HERE/"coordinate.json").read_text())
    out=[];cache={}
    for entry in src["(7, 7, 9)"]["open_orbits"]:
        base=entry["rank"]
        core=max(entry["blocks"],key=int.bit_count)
        prev=box_rank(core);best=prev;cert=None
        for target in range(prev+1,prev+25-base):
            key=(core,target)
            if key not in cache:cache[key]=certify(core,target)
            if not cache[key]:break
            best=target;cert=cache[key]
        item=dict(parts=entry["parts"],configuration_multiplicity=entry["size"],basic_rank=base,
                  core=core,core_lower=best,improved_rank=base+best-prev,flag=cert)
        out.append(item)
        (HERE/"pair-refined.json").write_text(json.dumps(out,indent=2)+"\n")
        print(core,base,item["improved_rank"],flush=True)
    singles=[]
    for entry in src["(7, 7, 7)"]["open_orbits"]:
        if not all(sorted(v.bit_count() for v in p)==[1,8] for p in entry["parts"]):continue
        core=max(entry["blocks"],key=int.bit_count)
        for target in range(box_rank(core)+1,box_rank(core)+25-entry["rank"]):
            cert=certify(core,target)
            singles.append([core,target,cert])
            if not cert:break
    (HERE/"three-singletons.json").write_text(json.dumps(singles,indent=2)+"\n")


if __name__=="__main__":main()
