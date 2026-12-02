"""Derive binary face controls from the published 55-addition straight-line program."""
from collections import Counter
from itertools import product
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
src = HERE.parents[1] / "addition-scout/published-cn122-certificate.json"
circuits = json.loads(src.read_bytes())["circuits"]
faces, records = [], []
for name in ("U_input_9_to_23","V_input_9_to_23","W_factor_9_to_23_before_transposition"):
    c = circuits[name]
    wires = [1 << i for i in range(9)]
    for g in c["gates"]:
        wires.append(wires[g["left"]] ^ wires[g["right"]])
    targets = [wires[e["slot"]] for e in c["outputs"]]
    counts = Counter(targets)
    assert max(counts.values()) == 2 and 0 not in counts
    faces.append(targets)
    records.append(" ".join(map(str,[len(c["gates"]),*targets])))
for i,j,k in product(range(9),repeat=3):
    got = sum(((a>>i)&(b>>j)&(c>>k)&1) for a,b,c in zip(*faces)) % 2
    assert got == (i%3==j//3 and j%3==k//3 and k%3==i//3)
(HERE/"known-face-inputs.txt").write_text("\n".join(records)+"\n")
print("729 coefficients checked")
