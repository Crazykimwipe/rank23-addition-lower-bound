"""Independent enumeration of labeled centers, beginning with the two boundary wires."""
from itertools import permutations
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent

def submasks(bits):
    part = bits
    while True:
        yield part
        if part == 0:
            break
        part = (part - 1) & bits

def symmetries():
    for rows in permutations(range(3)):
        for cols in permutations(range(3)):
            for transposed in (False, True):
                values = []
                for i in range(9):
                    r, c = rows[i // 3], cols[i % 3]
                    values.append(1 << (3*c+r if transposed else 3*r+c))
                table = [0] * 512
                for i in range(1,512):
                    bit = i & -i
                    table[i] = table[i ^ bit] ^ values[bit.bit_length()-1]
                yield table

def main():
    q = {(a,b):r for a,b,r in (map(int,x.split()) for x in
          (HERE/"marked-restrictions.txt").read_text().splitlines())}
    classes = [tuple(map(int,x.split())) for x in
               (HERE/"middle-cases.txt").read_text().splitlines()]
    labeled = {}
    for row in classes:
        a,b,x,y,*rest = row
        lower, upper = tuple(rest[:3]), tuple(rest[3:6])
        orbit = {}
        for g in symmetries():
            v,w,i,j = g[a],g[b],g[x],g[y]
            if i < j:
                key, bounds = (v,w,i,j), (lower,upper)
            else:
                key = (w,v,j,i)
                bounds = tuple((s[1],s[0],s[2]) for s in (lower,upper))
            orbit[key] = bounds
        assert len(orbit) == rest[6] and orbit.keys().isdisjoint(labeled)
        labeled.update(orbit)
    total, passed = 0, 0
    for x in range(1,512):
        for y in submasks(511 ^ x):
            if x >= y:
                continue
            rest = 511 ^ x ^ y
            for added_a in submasks(rest):
                a = x | added_a
                if a.bit_count() > 5:
                    continue
                free = rest ^ added_a
                for added_b in submasks(free):
                    b, c = y | added_b, free ^ added_b
                    if b.bit_count() > 5 or c.bit_count() > 4:
                        continue
                    total += 1
                    low = (q[a,x],q[b,y],q[c,0])
                    high = (23-q[511^a,0],23-q[511^b,0],23-q[a|b,x|y])
                    if sum(low)<=23<=sum(high) and all(l<=h for l,h in zip(low,high)):
                        assert labeled.pop((a,b,x,y)) == (low,high)
                        passed += 1
    assert not labeled and total == 590835 and passed == 7422 and len(classes) == 131
    results = dict(labeled_centers=total, feasible_centers=passed, orbits=len(classes))
    print(json.dumps(results))
    (HERE/"center-audit.json").write_text(json.dumps(results,indent=2)+"\n")

if __name__ == "__main__":
    main()
