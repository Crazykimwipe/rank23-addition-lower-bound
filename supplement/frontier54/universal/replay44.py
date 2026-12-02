"""Check the saved arithmetic and optionally rebuild the complete universal 44 search."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
PROFILES = HERE / "profiles"
EXPECTED = {"five": (642,30027224,287898), "six": (3044,92918348,1148309)}
NAMES = ["zero","one","two","three","four","five","six","seven","eight","nine","ten"]

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def profiles(path):
    # Term order is free. Keep the doubled/single distinction, orbit ID and
    # repeated profile rows, so that missing or duplicated results are detected.
    rows=[]
    for line in path.read_text().splitlines():
        doubled,single=line.split("|")
        orbit,*d=map(int,doubled.split())
        rows.append((orbit,tuple(sorted(d)),tuple(sorted(map(int,single.split())))))
    return sorted(rows)

def audit_previous(directory):
    for name in ("seven","eight","nine"):
        file="profiles-"+name+".txt"
        assert profiles(directory/"profiles"/file)==profiles(PROFILES/file)
    for name in EXPECTED:
        log="nine-walk-"+name+".txt"
        assert (directory/("nine-walk-rebuilt-"+name+".txt")).read_bytes()==(HERE/log).read_bytes()
        assert not (directory/("nine-profiles-rebuilt-"+name+".txt")).read_bytes()
    print("The independent run matches every weighted profile and every circuit-log byte.",flush=True)

def check(prefix=""):
    source = HERE.parent/"lower-bound"/"tomar-quotient-ranks.zst"
    assert sha(source) == "d1318331553642d3822a746d23be85017254b44573621a87db4c1c61c90b2d27"
    evidence=json.loads((PROFILES/"universal-certificate.json").read_bytes())
    assert evidence["universal_maximum_proved_at_most"]==6
    for k in (7,8,9):
        record=evidence["completed_nonrealizability"][str(k)]
        path=PROFILES/("profiles-"+NAMES[k]+".txt")
        assert sha(path)==record["profiles_sha256"]
        assert len(path.read_bytes().splitlines())==record["full_profiles"]
        assert sum(record["final_rejection_reason_counts"].values())==record["full_profiles"]
        assert "0" not in record["final_rejection_reason_counts"]
    for name,counts in EXPECTED.items():
        rows=[list(map(int,line.split())) for line in (HERE/("nine-walk-"+prefix+name+".txt")).read_text().splitlines()]
        assert [r[0] for r in rows]==list(range(counts[0]))
        assert (len(rows),sum(r[2] for r in rows),sum(r[3] for r in rows))==counts
        assert all(r[4]==0 for r in rows)
        assert (HERE/("nine-profiles-"+prefix+name+".txt")).read_bytes()==b""
    print("Verified the pinned input and recorded 7/8/9-double and 5/6-double circuit counts.",flush=True)

def run(args,directory,**kw):
    return subprocess.run([str(a) for a in args],cwd=directory,check=True,**kw)

def full():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    with tempfile.TemporaryDirectory() as tmp:
        def build(directory,stem):
            exe=Path(tmp)/stem
            run(["g++","-std=c++17","-O3",stem+".cpp","-o",exe],directory)
            return exe
        def py(directory,src,*extra):
            run([sys.executable,"-B",src,*extra],directory)
        py(HERE,"dense_table.py")
        py(PROFILES,"prepare.py")
        py(PROFILES,"pack_table.py")
        # The independent whole-orbit induction verifies that all input lists
        # cover every possible extension; a second anchored generator is supplied.
        py(PROFILES,"orbit_audit.py")
        enum=build(PROFILES,"complete")
        propagate=build(PROFILES,"propagate")
        for name in ("seven","eight","nine"):
            profile=Path(tmp)/("profiles-"+name+".txt")
            run([enum,"orbits-"+name+".txt","--rank" if name=="seven" else "--complete","-1",profile],PROFILES)
            assert profiles(profile)==profiles(PROFILES/profile.name)
            kept=Path(tmp)/("kept-"+name)
            run([propagate,profile,kept],PROFILES)
            assert kept.read_bytes()==b""
        test=Path(tmp)/"positive-results"
        run([propagate,"positive-profiles.txt",test],PROFILES)
        assert test.read_text().splitlines()==(PROFILES/"positive-profiles.txt").read_text().splitlines()
        grid=build(HERE,"nine_grid")
        refine=build(HERE,"nine_refine")
        walk=build(HERE,"nine_walk")
        for name,(rows,_,_) in EXPECTED.items():
            run([grid,name],HERE)
            run([refine,name],HERE)
            assert len((HERE/("nine-refined-"+name+".txt")).read_bytes().splitlines())==rows
            run([walk,name,"0",str(rows),"rebuilt-"+name],HERE)
        run([build(HERE,"audit_nine_walk")],HERE)
        py(HERE,"known_face_control.py")
        run([build(HERE,"audit_known_face")],HERE)
        check("rebuilt-")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true",help="recompute the enumerations with GNU C++17, NumPy and libzstd")
    parser.add_argument("--audit-previous",type=Path,help="compare all outputs of an earlier complete run to the archived profiles")
    opt=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    check()
    if opt.audit_previous is not None:
        audit_previous(opt.audit_previous)
    if opt.full:
        full()
