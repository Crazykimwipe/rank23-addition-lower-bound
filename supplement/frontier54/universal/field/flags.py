"""Search and verify coordinate substitution flags with a complete rectangular matrix product left."""
from functools import cache
from itertools import combinations,permutations,product
import json
from coordinate import HERE,TRI,points,box_rank


def subv(a):
    s=a
    while True:
        yield s
        if not s:return
        s=(s-1)&a


def axes(t):
    return tuple(sum(1<<v for v in {TRI[m][j] for m in points(t)}) for j in range(3))


@cache
def rectangles(mask):
    out=[]
    scores={(1,1,1):1,(1,1,2):2,(1,1,3):3,(1,2,2):4,(1,2,3):6,(1,3,3):9,
            (2,2,2):7,(2,2,3):11,(2,3,3):15,(3,3,3):19}
    for i,j,k in product(range(1,8),repeat=3):
        cells=0
        for a,b,c in product(points(i),points(j),points(k)):cells|=1<<(9*a+3*b+c)
        if cells&~mask:continue
        lo=scores[tuple(sorted(q.bit_count() for q in (i,j,k)))]
        out.append((lo,cells,axes(cells)))
    return sorted(out,reverse=True)


def uncontaminated(mask,mode,group,eliminated):
    q,r=(mode+1)%3,(mode+2)%3
    items=[TRI[t] for t in points(mask) if (group>>TRI[t][mode])&1]
    found={}
    for z in items:
        candidate=z[mode]
        if candidate in found:continue
        if (eliminated[q]>>z[q])&1 or (eliminated[r]>>z[r])&1:continue
        bad=False
        for u in items:
            if u==z:continue
            if (u[q]==z[q] or ((eliminated[q]>>u[q])&1)) and (u[r]==z[r] or ((eliminated[r]>>u[r])&1)):
                bad=True;break
        if not bad:found[candidate]=(z[q],z[r])
    return found


def protected(mask,anchor,eliminated,final):
    allowed=[x|y for x,y in zip(eliminated,final)]
    for n in points(mask&~anchor):
        if all((allowed[q]>>v)&1 for q,v in enumerate(TRI[n])):return False
    return True


def admissible_eliminations(mask,anchor,left,need):
    allowed=sum(v<<(9*i) for i,v in enumerate(left))
    limit=allowed.bit_count()-need
    excludes=[]
    for n in points(mask&~anchor):
        edge=sum(1<<(9*j+x) for j,x in enumerate(TRI[n]))&allowed
        if not edge:return
        excludes.append(edge)
    # A buffer must hit every term outside the anchor. Branch at an uncovered
    # term and extend each cover to the required size after it hits all terms.
    seen=set();covers=set()
    def visit(chosen):
        if chosen in seen:return
        seen.add(chosen)
        missing=[u for u in excludes if not u&chosen]
        slack=limit-chosen.bit_count()
        if missing:
            if not slack:return
            branch=min(missing,key=int.bit_count)
            for j in points(branch):visit(chosen|1<<j)
            return
        for pad in combinations(points(allowed^chosen),slack):
            buf=chosen|sum(1<<i for i in pad)
            covers.add(allowed^buf)
    visit(0)
    for e in sorted(covers):
        yield tuple((e>>(9*j))&511 for j in range(3))


def certify(mask,target):
    ext=axes(mask)
    for cost,anchor,final in rectangles(mask):
        left=tuple(e^f for e,f in zip(ext,final))
        need=target-cost
        if need<0:need=0
        if need>sum(q.bit_count() for q in left):continue
        for elim in admissible_eliminations(mask,anchor,left,need):
            assert protected(mask,anchor,elim,final)
            for order in permutations([q for q in range(3) if elim[q]]):
                past=[0,0,0];piv=[]
                for q in order:
                    good=uncontaminated(mask,q,elim[q],past)
                    if len(good)!=elim[q].bit_count():break
                    piv.append(good);past[q]=elim[q]
                else:
                    return dict(mask=mask,anchor=anchor,anchor_rank=cost,final=final,eliminated=elim,
                                order=order,protected_pivots=piv,certified=cost+need)
    return None


def detailed_shapes():
    from coordinate import count_shapes
    out={}
    for shape in ((6,6,6),(6,6,9)):
        model=count_shapes(shape)["open_orbits"][0]
        core=max(model["blocks"],key=int.bit_count)
        cert=certify(core,box_rank(core)+1)
        out[str(shape)]=cert
        print(shape,core,cert,flush=True)
    (HERE/"flag-results.json").write_text(json.dumps(out,indent=2)+"\n")

if __name__=="__main__":detailed_shapes()
