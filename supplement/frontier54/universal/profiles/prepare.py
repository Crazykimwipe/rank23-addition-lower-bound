"""Write unconditional quotient bounds for spaces that can be spanned by doubled points."""
import hashlib
import json
from pathlib import Path
import struct
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent.parent / "lower-bound"
sys.path.insert(0, str(SOURCE))
from extract_terminal_ranks import BIN_SHA, ZST_SHA, decompress


def main():
    compressed = (SOURCE / "tomar-quotient-ranks.zst").read_bytes()
    assert hashlib.sha256(compressed).hexdigest() == ZST_SHA
    raw = decompress(compressed)
    assert hashlib.sha256(raw).hexdigest() == BIN_SHA
    result = bytearray()
    count = [0] * 10
    for high, low, bound in struct.iter_unpack("<QQb7x", raw):
        key = (high << 64) | low
        d = (key.bit_length() + 8) // 9
        if d and bound <= 23 - 2*d:
            assert high < 256
            result.extend(struct.pack("<QBB", low, high, bound))
            count[d] += 1
    destination = HERE / "double-spans.bin"
    destination.write_bytes(result)
    manifest = {"source_sha256": BIN_SHA, "compressed_source_sha256": ZST_SHA,
                "count_by_dimension": count, "record_encoding": "<QBB (low,high,lb)",
                "output_sha256": hashlib.sha256(result).hexdigest(),
                "records": len(result)//10, "output_bytes": len(result)}
    (HERE / "double-spans.json").write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf-8")
    print(manifest)


if __name__ == "__main__":
    main()
