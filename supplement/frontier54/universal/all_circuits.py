"""An exact finite binary synthesis problem for the full standard-basis addition budget."""
import argparse,functools,hashlib,itertools,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent
try:
    import z3
except ImportError:
    sys.path.insert(0,str(Path(os.environ.get("TEMP","/tmp"))/"matmul-z3-v4134"))
    import z3

def mux(selector,items):
    bits=selector.size()
    a=list(items)+[items[-1]]*((1<<bits)-len(items))
    for i in range(bits):
        one=z3.Extract(i,i,selector)==1
        a=[z3.If(one,a[j+1],a[j]) for j in range(0,len(a),2)]
    return a[0]

def budget_profiles(total,minimum=9):
    # Padding at the end of a program can repeat a wire computation. The
    # transposed trace tensor admits every permutation of the three costs.
    return [(a,b,total-a-b) for a in range(minimum,total+1) for b in range(a,total+1)
            if total-a-b>=b]

def known_circuit():
    ref=json.loads((HERE.parents[1]/"addition-scout/published-cn122-certificate.json").read_bytes())
    circuits=ref["circuits"]
    gates=[];outputs=[];factors=[]
    for name in ("U_input_9_to_23","V_input_9_to_23","W_factor_9_to_23_before_transposition"):
        side=circuits[name];s=[tuple(sorted((v["left"],v["right"]))) for v in side["gates"]]
        gates.append(s);w=[1<<k for k in range(9)]
        for i,j in s:w.append(w[i]^w[j])
        output=[v["slot"] for v in side["outputs"]];outputs.append(output);factors.append([w[k] for k in output])
    order=sorted(range(23),key=lambda i:(factors[0][i],factors[1][i]))
    return gates,[[v[i] for i in order] for v in outputs]

def make(total,control=False,corrupt=False,strong=False):
    sol=z3.SolverFor("QF_BV"); choices=budget_profiles(total,10 if strong else 9)
    if control:choices=[(13,14,14)]
    limits=[max(p[i] for p in choices) for i in range(3)]
    budgets=[z3.BitVec("n"+str(i),5) for i in range(3)]
    sol.add(z3.Or(*(z3.And(*(x==n for x,n in zip(budgets,p))) for p in choices)))
    g=[];o=[];terms=[]
    for h,limit in enumerate(limits):
        wires=[z3.BitVecVal(1<<j,9) for j in range(9)];g.append([])
        for i in range(limit):
            a,b=(z3.BitVec(f"g{h}_{i}_{s}",5) for s in "ab")
            sol.add(z3.ULT(a,b),z3.ULT(b,len(wires)));g[h].append((a,b))
            v=z3.BitVec(f"w{h}_{i}",9);sol.add(v==mux(a,wires)^mux(b,wires))
            wires.append(v)
        if strong:
            sol.add(z3.Distinct(*wires,z3.BitVecVal(0,9)))
            if not control:
                for j in range(1,limit):
                    prev=9+j-1
                    a,b=g[h][j]
                    sol.add(z3.Implies(z3.And(z3.ULT(j,budgets[h]),a!=prev,b!=prev),
                                      z3.ULT(wires[prev],wires[prev+1])))
        o.append([]);terms.append([])
        for t in range(23):
            k=z3.BitVec(f"s{h}_{t}",5);v=z3.BitVec(f"t{h}_{t}",9)
            sol.add(z3.ULT(k,9+budgets[h]),v==mux(k,wires),v!=0)
            o[h].append(k);terms[h].append(v)
        if strong:
            doubled=[]
            for slot in range(len(wires)):
                indicators=[z3.If(k==slot,z3.BitVecVal(1,5),z3.BitVecVal(0,5)) for k in o[h]]
                multiplicity=sum(indicators)
                sol.add(z3.ULE(multiplicity,2))
                doubled.append(z3.If(multiplicity==2,z3.BitVecVal(1,5),z3.BitVecVal(0,5)))
            sol.add(z3.ULE(sum(doubled),6))
    keys=[z3.Concat(u,v) for u,v in zip(*terms[:2])]
    for a,b in zip(keys,keys[1:]):sol.add(z3.ULT(a,b))
    for i,j in itertools.product(range(9),repeat=2):
        mask=(1<<(3*(j%3)+i//3)) if i%3==j//3 else 0
        if corrupt and (i,j)==(0,0):mask^=1
        summands=[z3.If(z3.And(z3.Extract(i,i,u)==1,z3.Extract(j,j,v)==1),w,0)
                  for u,v,w in zip(*terms)]
        sol.add(functools.reduce(lambda a,b:a^b,summands)==mask)
    if control:
        gates,output=known_circuit()
        for h in range(3):
            links=list(zip(g[h],gates[h]))
            if strong and not corrupt:links=links[:-1]
            for (a,b),(i,j) in links:sol.add(a==i,b==j)
            for a,i in zip(o[h],output[h]):sol.add(a==i)
    return sol,(g,o,budgets),choices

def check_model(model,variables):
    g,o,ns=variables
    value=lambda x:model.eval(x,model_completion=True).as_long()
    gates=[];selectors=[];f=[]
    for side,terms,n in zip(g,o,ns):
        w=[1<<i for i in range(9)]
        ops=[(value(a),value(b)) for a,b in side[:value(n)]]
        for a,b in ops:w.append(w[a]^w[b])
        chosen=[value(v) for v in terms];f.append([w[i] for i in chosen])
        gates.append(ops);selectors.append(chosen)
    for i,j,k in itertools.product(range(9),repeat=3):
        expected=(i%3==j//3 and j%3==k//3 and k%3==i//3)
        assert sum((a>>i)&(b>>j)&(c>>k)&1 for a,b,c in zip(*f))%2==expected
    return {"gates":gates,"selectors":selectors,"verified_coefficients":729}

def main():
    parser=argparse.ArgumentParser();parser.add_argument("--seconds",type=int,default=120)
    parser.add_argument("--strong",action="store_true")
    args=parser.parse_args()
    report=[]
    for name,total,control,corrupt in (("positive-55",41,True,False),("changed-coefficient",41,True,True),("all-54",40,False,False)):
        sol,variables,profiles=make(total,control,corrupt,args.strong)
        if not control:
            text=sol.to_smt2()
            import gzip
            (HERE/("strong-54.smt2.gz" if args.strong else "all-54.smt2.gz")).write_bytes(gzip.compress(text.encode(),mtime=0))
        sol.set(timeout=args.seconds*1000);start=time.monotonic();res=sol.check()
        info={"case":name,"result":str(res),"profiles":profiles,"solver_seconds":round(time.monotonic()-start,2)}
        if res==z3.sat:info["witness"]=check_model(sol.model(),variables)
        if res==z3.unknown:info["reason"]=sol.reason_unknown()
        if control:assert res==(z3.unsat if corrupt else z3.sat),(name,res)
        report.append(info);print(name,res,flush=True)
    output="synthesis-strong.json" if args.strong else "synthesis.json"
    (HERE/output).write_text(json.dumps({"z3":z3.get_version_string(),"cases":report},indent=2),encoding="utf-8")
if __name__=="__main__":main()
