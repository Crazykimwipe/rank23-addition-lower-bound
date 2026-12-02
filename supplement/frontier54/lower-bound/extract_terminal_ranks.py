"""Extract the certified F2 lower bounds for 1,024 terminal restriction spaces.

Input is Tomar's unconditional tab_C3eD.bin.zst. Use python-zstandard or the
system zstd shared library. Only the compact derived JSON is needed for the
circuit-topology checker. The source SHA-256 is pinned in both encodings.
"""
import ctypes
import ctypes.util
import hashlib
import json
from pathlib import Path
import struct

ROOT = Path(__file__).resolve().parent
REV = "ecc17abf9983c6b3f94d538a0374131e548f548a"
ZST_SHA = "d1318331553642d3822a746d23be85017254b44573621a87db4c1c61c90b2d27"
BIN_SHA = "349056a0ea869130d63d33cb4604f8e25d599c3623f0cf166a3926d3ae0b54f8"
URL = f"https://raw.githubusercontent.com/tejasvi/rank333-f2/{REV}/data/tables/tab_C3eD.bin.zst"
BINARY_SIZE = 198_802_968
ALL = 511
ROOT_TERMINAL = 512


def decompress(blob):
    try:
        import zstandard
    except ImportError:
        library = ctypes.util.find_library("zstd")
        if library is None:
            library = r"C:\Program Files\Git\mingw64\bin\libzstd.dll"
        lib = ctypes.CDLL(library)
        lib.ZSTD_decompress.argtypes = [
            ctypes.c_void_p, ctypes.c_size_t, ctypes.c_char_p, ctypes.c_size_t]
        lib.ZSTD_decompress.restype = ctypes.c_size_t
        buf = ctypes.create_string_buffer(BINARY_SIZE)
        size = lib.ZSTD_decompress(buf, BINARY_SIZE, blob, len(blob))
        if size != BINARY_SIZE:
            raise ValueError(f"zstd returned {size}")
        return buf.raw
    return zstandard.ZstdDecompressor().decompress(blob)


def rref_key(rows):
    pivots = [0]*9
    for item in rows:
        for j in range(8,-1,-1):
            if not item & (1 << j):
                continue
            if pivots[j]:
                item ^= pivots[j]
            else:
                pivots[j] = item
                break
    for j in range(9):
        if pivots[j]:
            for i in range(j+1,9):
                if pivots[i] & (1 << j):
                    pivots[i] ^= pivots[j]
    basis = [v for v in reversed(pivots) if v]
    return sum(v << (9*i) for i,v in enumerate(basis))


def annihilator(terminals):
    support = terminals & ALL
    rows = [1 << j for j in range(9) if not support & (1 << j)]
    if not terminals & ROOT_TERMINAL:
        rows.append(support)
    return rref_key(rows)


def derive():
    file = ROOT / "tomar-quotient-ranks.zst"
    compressed = file.read_bytes()
    if hashlib.sha256(compressed).hexdigest() != ZST_SHA:
        raise ValueError("unexpected compressed archive")
    raw = decompress(compressed)
    if hashlib.sha256(raw).hexdigest() != BIN_SHA:
        raise ValueError("unexpected expanded table")
    keys = [annihilator(q) for q in range(1024)]
    wanted = set(keys)
    values = {}
    for hi,lo,lb in struct.iter_unpack("<QQb7x",raw):
        key = (hi << 64) | lo
        if key in wanted:
            values[key] = lb
    # The full annihilator (zero tensor) is absent. At annihilator 0 the
    # older unconditional generator table stores 20; Tomar's final theorem is 23.
    values[rref_key([1 << j for j in range(9)])] = 0
    values[0] = 23
    table = [values[k] for k in keys]
    out = {"source_url":URL, "compressed_sha256":ZST_SHA, "binary_sha256":BIN_SHA,
           "degree":9, "parity_terminal_bit":ROOT_TERMINAL,
           "terminal_restriction_lower_bounds":table}
    (ROOT/"terminal-ranks.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
    return table


if __name__ == "__main__":
    from collections import Counter
    from math import comb
    t = derive()
    print("Q containing parity terminal: arbitrary coordinate restrictions")
    print("minimum number of factors simultaneously meeting both coordinate parts")
    for d in range(1,5):
        print(d,dict(Counter(t[512|s]+t[512|(511^s)]-23 for s in range(512) if s.bit_count()==d)))
    print("edge cut: lower bound on sum of ranks of the two disjoint terminal subtrees")
    for d in range(1,10):
        print(d,dict(Counter(t[s]+t[1023^s] for s in range(512) if s.bit_count()==d)))
