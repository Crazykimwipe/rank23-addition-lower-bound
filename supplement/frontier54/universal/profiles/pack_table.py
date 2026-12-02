"""Index the certified all-subspace table by pivot pattern and RREF free bits."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent.parent / "lower-bound"
sys.path.insert(0, str(SOURCE))
from audit_table import row_bits
from extract_terminal_ranks import BIN_SHA, ZST_SHA, decompress


def rank_maps():
    start = np.zeros(512, dtype=np.int32)
    packed = np.zeros((512,512), dtype=np.int32)
    size = 0
    for mask in range(512):
        start[mask] = size
        shift = 0
        for j in range(9):
            if not (mask & (1 << j)):
                continue
            free = [i for i in range(j) if not (mask & (1 << i))]
            for row in range(1 << j, 2 << j):
                packed[mask,row] = sum(((row >> i) & 1) << (shift + k) for k,i in enumerate(free))
            shift += len(free)
        size += 1 << shift
    assert size == 8283458
    return start, packed


def main():
    compressed = (SOURCE / "tomar-quotient-ranks.zst").read_bytes()
    assert hashlib.sha256(compressed).hexdigest() == ZST_SHA
    raw = decompress(compressed)
    assert hashlib.sha256(raw).hexdigest() == BIN_SHA
    dtype = np.dtype([("high", "<u8"), ("low", "<u8"), ("bound", "i1"), ("pad", "V7")])
    records = np.frombuffer(raw, dtype=dtype)
    starts, pack = rank_maps()
    high_bit = np.array([0]+[1 << (i.bit_length()-1) for i in range(1,512)], dtype=np.uint16)
    dense = np.full(8283458, 255, dtype=np.uint8)
    for j in range(0,len(records),65536):
        part = records[j:j+65536]
        rows = np.column_stack([row_bits(part["high"],part["low"],i) for i in range(9)])
        mask = np.bitwise_or.reduce(high_bit[rows], axis=1)
        ix = starts[mask] + np.sum(pack[mask[:,None],rows], axis=1)
        dense[ix] = part["bound"]
    assert np.count_nonzero(dense==255) == 1 and dense[-1] == 255 and dense[0] == 20
    dense[0], dense[-1] = 23, 0
    blob = dense.tobytes()
    (HERE / "indexed-ranks.bin").write_bytes(blob)
    record = {"source_sha256": BIN_SHA, "sha256": hashlib.sha256(blob).hexdigest(), "bytes": len(blob)}
    (HERE / "indexed-ranks.json").write_text(json.dumps(record, indent=2)+"\n", encoding="utf-8")
    print(record)


if __name__ == "__main__":
    main()
