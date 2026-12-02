"""Test all one-pair GL2 recombinations of the 55-addition record in its published basis."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from math import gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parent
UNITS = {tuple(int(i == j) for i in range(9)) for j in range(9)}


def normalized(v):
    common = gcd(*v)
    if next(x for x in v if x) < 0:
        common = -common
    return tuple(x // common for x in v)


def column_combinations(pair, point):
    s, t = point
    return normalized(tuple(s*x + t*y for x, y in zip(*pair)))


@lru_cache(maxsize=200000)
def constraint(coords):
    """Return integer linear equations for membership in the span of one or two columns."""
    first = coords[0]
    a = next(i for i, x in enumerate(first) if x)
    if len(coords) == 1:
        return (a, a, first[a], (0,)*9, first)
    second = coords[1]
    b = next(j for j in range(9) if first[a]*second[j] != second[a]*first[j])
    det = first[a]*second[b] - second[a]*first[b]
    cof1 = tuple(second[b]*x-first[b]*y for x,y in zip(first,second))
    cof2 = tuple(first[a]*y-second[a]*x for x,y in zip(first,second))
    return a, b, det, cof1, cof2


def residual(v, form):
    a, b, det, c1, c2 = form
    return tuple(det*x - v[a]*y - v[b]*z for x,y,z in zip(v,c1,c2))


def exceptional(pencil, constants):
    points = set()
    for d in (1, 2):
        for cols in combinations(sorted(constants), d):
            form = constraint(cols)
            a, b = (residual(v, form) for v in pencil)
            j = next((i for i in range(9) if a[i] or b[i]), None)
            if j is None:
                continue
            s, t = normalized((b[j], -a[j]))
            if all(s*x+t*y == 0 for x,y in zip(a,b)):
                points.add((s,t))
    return points


@lru_cache(maxsize=400000)
def collinear(first, second, third):
    a,b,det,c1,c2 = constraint((first,second))
    return all(det*x == third[a]*y + third[b]*z for x,y,z in zip(third,c1,c2))


@lru_cache(maxsize=30000)
def face_bound(targets):
    available = set(UNITS)
    missing = set(targets) - available
    lower = len(missing)
    while missing:
        newly_reached = set()
        for target in missing:
            if any(collinear(*sorted((x,y,target))) for x,y in combinations(available,2)):
                newly_reached.add(target)
        if not newly_reached:
            return lower + 1
        available.update(newly_reached)
        missing.difference_update(newly_reached)
    return lower


def bound(points):
    return face_bound(tuple(sorted(set(points))))


def check_pencil(left, right, unchanged):
    # The unordered directions of both output pairs are indexed by the same two
    # distinct P1 points. Orthogonal complement on the second face is in right[1].
    exceptional_points = exceptional(left[1], left[0] | UNITS) | exceptional(right[1], right[0] | UNITS)
    generics = []
    trial = 0
    while len(generics) < 2:
        if (1, trial) not in exceptional_points:
            generics.append((1, trial))
        trial += 1
    test_points = sorted(exceptional_points | set(generics))
    costs = Counter()
    survivors = []
    within_record = []
    for p, q in combinations(test_points, 2):
        lbs = [bound(c | {column_combinations(pencil,p),column_combinations(pencil,q)})
               for c,pencil in (left,right)]
        cost = 14 + unchanged + sum(lbs)
        costs[cost] += 1
        if cost <= 55:
            within_record.append([p,q,cost])
        if cost <= 54:
            survivors.append([p,q,cost])
    return {"exceptional_points":sorted(exceptional_points), "generic_representatives":generics,
            "case_histogram":dict(costs), "budget54":survivors, "budget55":within_record}


def main():
    cert = json.loads((ROOT/"addition-scout/published-cn122-certificate.json").read_bytes())
    f = cert["factor_coefficients"]
    # Ordinary C_ik order or cyclic C_ki differ by a fixed permutation of nine input coordinates.
    faces = [list(map(tuple,f["alpha_U_23x9"])),list(map(tuple,f["beta_V_23x9"])),
             list(zip(*f["gamma_task_9x23"]))]
    pr = [list(map(normalized,face)) for face in faces]
    assert [len(set(side)) for side in pr] == [20,20,20]
    output = []
    for h, face in enumerate(pr):
        first, second = (h+1)%3,(h+2)%3
        for i,j in combinations(range(23),2):
            if face[i] != face[j]:
                continue
            x, y = faces[h][i],faces[h][j]
            k = next(k for k in range(9) if x[k])
            # Clear the shared factor proportionality without choosing a fractional coordinate.
            c = tuple(x[k] * a for a in faces[second][i])
            e = tuple(y[k] * a for a in faces[second][j])
            pencils = [(faces[first][i],faces[first][j]), (tuple(-a for a in e),c)]
            assert all(normalized(a) != normalized(b) for a,b in pencils)
            inputs = [({v for l,v in enumerate(pr[m]) if l not in (i,j)},p)
                      for m,p in zip((first,second),pencils)]
            output.append({"shared_slot":h,"terms":[i,j],**check_pencil(*inputs,bound(pr[h]))})
    result = {"record_replayed_additions":55,"fixed_standard_basis":True,
              "rule":"arbitrary invertible two-by-two refactorization of two summands proportional in one slot",
              "pairs":output}
    (ROOT/"record-flips.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print("pairs",len(output),"distinct projective parameter examples",sum(sum(r["case_histogram"].values()) for r in output),
          "surviving examples at 54",sum(len(r["budget54"]) for r in output))


if __name__ == "__main__":
    main()
