"""Assemble an offline supplement for the 44-addition paper, with a byte manifest."""
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from replay44 import check

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
def main():
    check()
    core="""nine.md rank23-universal-additions.tex replay44.py package44.py dense_table.py fanout.cpp nine_grid.cpp nine_refine.cpp nine_walk.cpp audit_nine_walk.cpp known_face_control.py audit_known_face.cpp conflicting-flats.txt nine-walk-five.txt nine-walk-six.txt nine-profiles-five.txt nine-profiles-six.txt all_circuits.py strong-54.smt2.gz synthesis-strong.json""".split()
    core += "ten.md ten_obstruction.py ten-four-obstructions.json ten-profiles-four.txt ten-walk-four.txt".split()
    centroid="""README.md separator_table.py middle_gates.py verify_centers.py audit_fanout.cpp center-audit.json marked-restrictions.txt middle-cases.txt fanout-exact-cases.txt all-54.smt2.gz synthesis.json""".split()
    geometry="""README.md prepare.py pack_table.py orbit_audit.py orbits.py double_search.cpp complete.cpp propagate.cpp fast_complete.cpp pencil_bounds.hpp positive-profiles.txt positive.json positive-verified.txt double-spans.json indexed-ranks.json orbit-audit.json universal-certificate.json proof-seven.txt proof-eight.txt proof-nine.txt six-progress.json six-shapes.json six-completed-proof.txt""".split()
    names=("three","four","five","six","seven","eight","nine")
    geometry += ["orbits-"+n+".txt" for n in names]+["profiles-"+n+".txt" for n in names[-3:]]
    files=([HERE/n for n in core+centroid]+[HERE/"profiles"/n for n in geometry]+
        [HERE.parent/"lower-bound"/n for n in ("extract_terminal_ranks.py","audit_table.py","tree_bound.py","tomar-quotient-ranks.zst","README.md","table-audit.json")]+
        [ROOT/"addition-scout"/"published-cn122-certificate.json"])
    files += [HERE/"field"/n for n in ("README.md","coordinate.py","flags.py","refine.py","audit.py","audit.json","torus.py","torus-control.json","coordinate.json","pair-refined.json","flag-results.json","koszul.py","koszul-control.json","three-singletons.json")]
    files += [ROOT/n for n in ("record_flips.py","addition-scout/check_circuits.py","addition-scout/screen.py","frontier54/construction/seeds.txt")]
    note="""# Reproducing the 44-addition lower bound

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
"""
    out=ROOT/"output"/"rank23-universal-44-supplement.zip"
    manifest={}
    with ZipFile(out,"w") as z:
        def put(n,b):
            entry=ZipInfo(n,(2026,12,2,0,0,0));entry.compress_type=ZIP_DEFLATED
            z.writestr(entry,b);manifest[n]=hashlib.sha256(b).hexdigest()
        put("README.md",note.encode())
        for f in sorted(files):put(f.relative_to(ROOT).as_posix(),f.read_bytes())
        put("SHA256.json",(json.dumps(manifest,indent=2,sort_keys=True)+"\n").encode())
    with ZipFile(out) as z:
        assert z.testzip() is None
        m=json.loads(z.read("SHA256.json"))
        assert set(z.namelist())==set(m)|{"SHA256.json"}
        assert all(hashlib.sha256(z.read(n)).hexdigest()==h for n,h in m.items())
    print(out.stat().st_size,len(m),hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=="__main__":main()
