"""Independently check that the quotient table represents each proper subspace once."""
import hashlib
import json
from pathlib import Path

import numpy as np

from extract_terminal_ranks import BIN_SHA, ZST_SHA, decompress

HERE = Path(__file__).resolve().parent
N = 9


def gaussian_counts(n):
    """Number of subspaces of each dimension over F2."""
    row = [1]
    for _ in range(n):
        row = [
            (row[d-1] if d else 0) + ((1 << d) * row[d] if d < len(row) else 0)
            for d in range(len(row) + 1)
        ]
    return row


def row_bits(high, low, index):
    shift = N * index
    if shift > 63:
        packed = high >> (shift - 64)
    elif shift == 63:
        packed = (low >> 63) | (high << 1)
    else:
        packed = low >> shift
    return (packed & 511).astype(np.uint16)


def audit():
    compressed = (HERE / "tomar-quotient-ranks.zst").read_bytes()
    assert hashlib.sha256(compressed).hexdigest() == ZST_SHA
    raw = decompress(compressed)
    assert hashlib.sha256(raw).hexdigest() == BIN_SHA
    dtype = np.dtype([("high", "<u8"), ("low", "<u8"), ("bound", "i1"), ("pad", "V7")])
    records = np.frombuffer(raw, dtype=dtype)
    expected = gaussian_counts(N)
    counts = np.zeros(N + 1, dtype=np.int64)
    high_bit = np.array([0] + [1 << (i.bit_length() - 1) for i in range(1, 512)], dtype=np.uint16)
    for start in range(0, len(records), 65536):
        chunk = records[start:start + 65536]
        high, low = chunk["high"], chunk["low"]
        assert np.all((high >> (81 - 64)) == 0)
        rows = np.column_stack([row_bits(high, low, i) for i in range(N)])
        pivots = high_bit[rows]
        previous, following = pivots[:, :-1], pivots[:, 1:]
        assert np.all((previous > following) | ((previous == 0) & (following == 0)))
        mask = np.bitwise_or.reduce(pivots, axis=1)
        assert np.all((rows & mask[:, None]) == pivots)
        counts += np.bincount(np.count_nonzero(rows, axis=1), minlength=N + 1)

    keys = np.empty(len(records), dtype=[("high", "<u8"), ("low", "<u8")])
    keys["high"], keys["low"] = records["high"], records["low"]
    keys.sort(order=["high", "low"], kind="quicksort")
    repeated = (keys["high"][:-1] == keys["high"][1:]) & (keys["low"][:-1] == keys["low"][1:])
    assert not np.any(repeated)
    assert counts.tolist() == expected[:-1] + [0]
    zero = records[(records["high"] == 0) & (records["low"] == 0)]["bound"].tolist()
    assert zero == [20]
    return {
        "binary_sha256": BIN_SHA,
        "record_count": len(records),
        "all_subspace_count": sum(expected),
        "all_subspaces_by_dimension": expected,
        "records_by_dimension": counts.tolist(),
        "all_keys_canonical_rref": True,
        "repeated_keys": 0,
        "only_missing_subspace": "whole 9-dimensional space",
        "raw_bound_for_zero_subspace": zero[0],
    }


if __name__ == "__main__":
    result = audit()
    (HERE / "table-audit.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(result)
