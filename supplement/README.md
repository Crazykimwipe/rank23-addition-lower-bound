# Reproducing the 44-addition lower bound

Read frontier54/universal/nine.md and frontier54/universal/profiles/README.md for the proof.
From the top of this archive, run:

    python3 -B frontier54/universal/replay44.py
    python3 -B frontier54/universal/replay44.py --full

The first invocation checks saved numerical evidence and hashes. The second regenerates the
doubled-set orbit coverage, tensor filters, grid and circuit enumerations and positive controls.
For the additional 44+s bound, verify the eight short certificates with:

    python3 -B frontier54/universal/ten_obstruction.py

The three regeneration commands for that separate ten-gate enumeration are in ten.md.
The full run writes intermediate files beside the sources. It requires a little-endian Linux
system, GNU C++17, Python 3.10 or later, NumPy and libzstd or python-zstandard. Use a writable
extraction directory. SHA256.json identifies every other file by its uncompressed bytes.

The core verifier runs offline. Tomar's original compressed quotient table is included verbatim
from https://github.com/tejasvi/rank333-f2/tree/ecc17abf9983c6b3f94d538a0374131e548f548a .
The accompanying 54-addition SMT instance and the any-field 35 proof are separate resources.
Further experiments referenced by the lab notes are outside the core replay.
