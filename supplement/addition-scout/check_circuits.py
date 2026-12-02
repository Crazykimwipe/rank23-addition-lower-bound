"""Independently replay the published record and test if the screened representatives reach 54."""
import hashlib
import json
from itertools import combinations_with_replacement, product
from screen import BASIS, HERE, RADIX, TARGET, vector_info


def replay(circuit):
    n = circuit["input_count"]
    wires = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    for gate in circuit["gates"]:
        assert gate["slot"] == len(wires) and gate["left_sign"] in (-1, 1) and gate["right_sign"] in (-1, 1)
        a, b = wires[gate["left"]], wires[gate["right"]]
        wires.append(tuple(gate["left_sign"] * x + gate["right_sign"] * y for x, y in zip(a, b)))
    assert len(wires) - n == circuit["gate_count"]
    return [tuple(o["sign"] * x for x in wires[o["slot"]]) for o in circuit["outputs"]]


def brent(faces):
    """Raw format U_ij, V_jk, W_ki, with all three modes in row-major storage."""
    u, v, w = [[tuple(row) for row in face] for face in faces]
    residuals = []
    for x, y, z in product(range(9), repeat=3):
        i, j = divmod(x, 3)
        jj, k = divmod(y, 3)
        kk, ii = divmod(z, 3)
        expected = int(i == ii and j == jj and k == kk)
        actual = sum(a[x] * b[y] * c[z] for a, b, c in zip(u, v, w))
        residuals.append(actual - expected)
    return residuals


def close(known, targets, history):
    available = set(known)
    gates = list(history)
    while True:
        changed = False
        for t in sorted(targets - available):
            for x in sorted(available):
                for sx in (x, -x):
                    y = t - sx
                    if abs(y) in available:
                        gates.append((t, sx, y))
                        available.add(t)
                        changed = True
                        break
                if t in available:
                    break
        if not changed:
            return available, gates


def extras(known):
    out = {}
    for x, y in combinations_with_replacement(sorted(known), 2):
        for t, a, b in ((x + y, x, y), (y - x, y, -x)):
            if t and t not in known:
                out.setdefault(t, (t, a, b))
    return out


def solve(side, max_extras):
    targets = frozenset(vector_info(tuple(row))[0] for row in side) - BASIS
    explored = [0] * (max_extras + 1)

    def visit(known, history, depth):
        explored[depth] += 1
        saturated, gates = close(known, targets, history)
        if targets.issubset(saturated):
            return gates
        if depth == 0:
            return None
        for new, gate in extras(saturated).items():
            got = visit(saturated | {new}, [*gates, gate], depth - 1)
            if got is not None:
                return got
        return None

    solution = visit(BASIS, [], max_extras)
    return len(targets), solution, explored


def independent_control():
    path = HERE / "published-cn122-certificate.json"
    source = json.loads(path.read_text())
    c, fac = source["circuits"], source["factor_coefficients"]
    u, v, w_out = [replay(c[key]) for key in ("U_input_9_to_23", "V_input_9_to_23", "W_output_task_23_to_9")]
    assert u == list(map(tuple, fac["alpha_U_23x9"]))
    assert v == list(map(tuple, fac["beta_V_23x9"]))
    assert w_out == list(map(tuple, fac["gamma_task_9x23"]))
    w = [tuple(w_out[3*(i%3) + i//3][r] for i in range(9)) for r in range(23)]
    assert replay(c["W_factor_9_to_23_before_transposition"]) == w
    assert not any(brent((u, v, w)))
    exact = []
    for side in (u, v, w):
        floor, result, _ = solve(side, 0)
        assert result is None
        _, result, _ = solve(side, 1)
        assert result is not None and len(result) == floor + 1
        exact.append(len(result))
    assert exact == [13, 14, 14]
    out = {"source_revision": "34949f9ce50a89a5ad6b47a17f5834ad5a87a2fb",
           "certificate_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
           "gate_counts_replayed": [13, 14, 28], "two_sided_lower_and_upper": exact,
           "brent_checks_over_integers": 729, "brent_residual_nonzero": 0, "total": sum(exact) + 14}
    (HERE / "control-results.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


def main():
    print(independent_control(), flush=True)
    candidates_path = HERE / "fixed-candidates.jsonl"
    if not (HERE / "screen-results.json").exists():
        return
    candidates = [json.loads(line) for line in candidates_path.read_text().splitlines()]
    outcomes = []
    for cand in candidates:
        faces = cand["faces"]
        assert not any(brent(faces))
        floors, lower, resolved = cand["fixed_nonbasis"], [], []
        witnesses = []
        for side, floor in zip(faces, floors):
            floor2, gates, _ = solve(side, 0)
            assert floor2 == floor
            lower.append(floor + (gates is None))
            resolved.append(gates is not None)
            witnesses.append(gates)
        for budget in (1, 2):
            if sum(lower) + 14 > TARGET:
                break
            for k, side in enumerate(faces):
                if resolved[k]:
                    continue
                _, gates, _ = solve(side, budget)
                if gates is None:
                    lower[k] = floors[k] + budget + 1
                else:
                    witnesses[k] = gates
                    resolved[k] = True
                    lower[k] = len(gates)
                if sum(lower) + 14 > TARGET:
                    break
        status = "rejected" if sum(lower) + 14 > TARGET else ("witness" if all(resolved) else "open")
        row = {"name": cand["name"], "floor": floors, "lower": lower, "upper_equals_lower": resolved,
               "sum_lower": sum(lower) + 14, "status": status}
        if status == "witness":
            row["packed_gates"] = witnesses
        outcomes.append(row)
    (HERE / "fixed-results.json").write_text(json.dumps(outcomes, indent=2) + "\n")
    from collections import Counter
    print(len(outcomes), Counter(o["status"] for o in outcomes), flush=True)


if __name__ == "__main__":
    main()
