"""Exact lower-bound sieve on the pinned 62,029 published 3x3 rank-23 representatives."""
from collections import Counter, defaultdict
from functools import lru_cache
import hashlib
import gzip
from itertools import combinations
import json
import math
from pathlib import Path
import tarfile


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "rank23-500c2942.tar.gz"
REVISION = "500c2942cf213d8506a9be76118d3c8d06ba5c05"
RADIX = 1 << 24
BASIS = frozenset(RADIX ** i for i in range(9))
TARGET = 54


def primitive(values):
    divisor = math.gcd(*values)
    if divisor == 0:
        raise ValueError("zero factor")
    if next(x for x in values if x) < 0:
        divisor = -divisor
    return tuple(x // divisor for x in values)


@lru_cache(maxsize=250000)
def vector_info(row):
    # Balanced-base packing is injective for the inputs and all bounded-depth sums we inspect.
    assert max(map(abs, row)) < RADIX // 64
    packed = abs(sum(x * RADIX ** i for i, x in enumerate(row)))
    projective = primitive(row)
    return packed, projective


@lru_cache(maxsize=250000)
def rank_one_edge(row):
    pivot = next(i for i, x in enumerate(row) if x)
    r, c = divmod(pivot, 3)
    column = tuple(row[j * 3 + c] for j in range(3))
    line = row[3*r:3*r+3]
    if any(row[3*i+j] * row[pivot] != column[i] * line[j] for i in range(3) for j in range(3)):
        return None
    return primitive(column), primitive(line)


@lru_cache(maxsize=150000)
def grid_cap(edges):
    """Upper bound on rank-one directions supported by a 3-by-3 coordinate grid.

    We ignore independence among the selected left/right lines, a safe relaxation.
    """
    if len(edges) <= 3:
        return len(edges)
    left = {x for x, _ in edges}
    right = {y for _, y in edges}
    if len(left) > len(right):
        edges = tuple((y, x) for x, y in edges)
        left = right
    best = 0
    for lines in combinations(left, min(3, len(left))):
        counts = Counter(y for x, y in edges if x in lines)
        best = max(best, sum(n for _, n in counts.most_common(3)))
        if best == 9:
            break
    return best


def make_faces(lines, ring):
    faces = []
    for line in lines:
        a = list(map(int, line.split()))
        if ring == "Q":
            assert len(a) == 414
            face = []
            for start in range(0, len(a), 18):
                nums, dens = a[start:start+18:2], a[start+1:start+18:2]
                multiple = math.lcm(*dens)
                face.append(tuple(x * (multiple // y) for x, y in zip(nums, dens)))
            faces.append(face)
        else:
            assert len(a) == 207
            faces.append([tuple(a[i:i+9]) for i in range(0, len(a), 9)])
    assert len(faces) == 3
    return faces


def analyze(faces):
    infos = [[vector_info(row) for row in face] for face in faces]
    packed = [{p for p, _ in info} for info in infos]
    fixed = [len(side - BASIS) for side in packed]
    projective = [{v for _, v in info} for info in infos]
    edges = [{rank_one_edge(v) for v in side} - {None} for side in projective]
    coarse = 14 + sum(len(s) - min(9, len(es)) for s, es in zip(projective, edges))
    orbit = coarse
    if coarse <= TARGET:
        orbit = 14 + sum(len(s) - grid_cap(tuple(sorted(es))) for s, es in zip(projective, edges))
    return fixed, coarse, orbit


def main():
    rings = Counter()
    fixed_hist, orbit_hist, coarse_hist = defaultdict(Counter), defaultdict(Counter), defaultdict(Counter)
    raw_out = HERE / "fixed-candidates.jsonl"
    orbit_out = HERE / "orbit-candidates.jsonl"
    total = 0
    with raw_out.open("w", encoding="utf-8") as fixed_file, orbit_out.open("w", encoding="utf-8") as orbit_file:
        with gzip.open(ARCHIVE, "rb") as source, tarfile.open(fileobj=source, mode="r|", bufsize=65536) as archive:
            for member in archive:
                if "/schemes/" not in member.name or not member.name.endswith(".txt"):
                    continue
                name = member.name.rsplit("/", 1)[1][:-4]
                ring = name.rsplit("_", 1)[1]
                raw = archive.extractfile(member).read()
                header, *lines = raw.splitlines()
                assert header == b"3 3 3 23" and ring in {"ZT", "Z", "Q"}
                faces = make_faces(lines, ring)
                fixed, coarse, orbit = analyze(faces)
                rings[ring] += 1
                if ring != "Q":
                    fixed_hist[ring][14 + sum(fixed)] += 1
                orbit_hist[ring][orbit] += 1
                coarse_hist[ring][coarse] += 1
                if (ring != "Q" and 14 + sum(fixed) <= TARGET) or orbit <= TARGET:
                    row = {"name": name, "ring": ring, "data_sha256": hashlib.sha256(raw).hexdigest(),
                           "fixed_nonbasis": fixed if ring != "Q" else None,
                           "orbit_lb": orbit, "coarse_orbit_lb": coarse}
                    if ring != "Q" and 14 + sum(fixed) <= TARGET:
                        fixed_file.write(json.dumps({**row, "faces": faces}, separators=(",", ":")) + "\n")
                    if orbit <= TARGET:
                        orbit_file.write(json.dumps(row, separators=(",", ":")) + "\n")
                total += 1
                if total % 10000 == 0:
                    print(total, "visited", flush=True)
    assert total == 62029
    result = {"revision": REVISION, "archive_sha256": hashlib.sha256(ARCHIVE.read_bytes()).hexdigest(),
              "target": TARGET, "entries": total, "rings": rings, "fixed_floor_hist": fixed_hist,
              "orbit_floor_hist": orbit_hist, "coarse_orbit_floor_hist": coarse_hist}
    (HERE / "screen-results.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print("done", rings, {k: sum(v for x, v in h.items() if x <= TARGET) for k, h in fixed_hist.items()},
          {k: sum(v for x, v in h.items() if x <= TARGET) for k, h in orbit_hist.items()}, flush=True)


if __name__ == "__main__":
    main()
