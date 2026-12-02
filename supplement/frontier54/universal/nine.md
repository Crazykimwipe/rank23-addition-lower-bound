# Exclusion of nine-addition faces

Every ordinary binary length-23 algorithm for 3-by-3 matrix multiplication needs at least ten additions on each nine-input face. Its ordinary cost is at least **44 additions**. An integer algorithm with integer constants has the same lower bound by reduction modulo two.

## A short list independent of known algorithms

Let D be the set of doubled vectors on the face. Each vector is used at most twice, by the quotient bound for a point. With k doubled vectors, there are 23−k distinct targets. At most eighteen distinct vectors are available from nine inputs and nine gates. Therefore k is at least five. The independent doubled-set search excludes k greater than six by necessary tensor conditions. For k=5 and k=6, respectively 156 and 200 representatives include every possible D modulo invertible left and right 3-by-3 matrices and transpose. These lists may contain sets that occur in no decomposition. [Proof and controls](profiles/README.md)

A standard coordinate grid transported to the frame of D is an outer product grid formed from two bases of the three-dimensional binary space. Each has 28 unordered bases, since there are 168 ordered bases. Enumerate the 784 pairs; row and column permutations and transpose preserve the cost. Bringing D to standard coordinates and reducing by these 72 symmetries covers all relevant placements. Nine-bit masks give the matrix in row-major order.

Write h for the number of standard axes absent from the targets. Among the targets, 14−k+h are nonaxes and therefore each costs at least one gate. A minimum circuit may be chosen without zero or duplicate wires. Hence at most k−5−h further gates can compute a direction used only as an intermediate. For k=5 all nine axes are targets and no helper is available. For k=6 either all axes occur and at most one helper is available, or eight axes occur and there is no helper. Unused inputs remain available as operands.

Fix the doubled directions and these required axes in the current coordinates. The prescribed multiplicity of an axis in D is two. For any subspace H the total number of occurrences in H is at most 23−q(H), with q supplied by the published quotient bounds. First test 2,956 distinct subspaces comprising coordinate pieces, hyperplanes and grid symmetries of earlier witnesses. A saturated flat removes all its vectors from the remaining singleton pool. If the capacity inside a flat plus the number of possible outside points is too small, the row is impossible. Next test every subset of the prescribed points, with its full multiplicity, at its span. Every allowed new singleton must itself extend the fixed part under these same inequalities.

With no helper, close the available axes under those XORs that land among target candidates or already prescribed targets. With one helper, first take this closure, try each reachable XOR of two present wires as a helper, then close again. This relaxed test may allow many more outputs than the budget. It safely excludes a frame when the mandatory targets or enough optional targets cannot be reached. [Grid transforms and first cuts](nine_grid.cpp) · [Fixed subsets and closure](nine_refine.cpp)

| Doubled directions | Standard placements | Placements with marked absent axes | After initial cuts | After testing all fixed subsets | After singleton and reachability tests |
|---|---:|---:|---:|---:|---:|
| 5 | 56,998 | 56,998 | 23,908 | 1,051 | 642 |
| 6 | 97,117 | 870,092 | 170,637 | 5,788 | 3,044 |

## Exhaustive circuit test

For each row maintain its known wires and the optional singletons that remain eligible. Automatically add all mandatory nonaxes computable from the known wires. This only changes their order of construction. Each costs one of the gates already budgeted for mandatory targets. Branch on an available XOR that will be a selected singleton. When several are currently reachable, a branch choosing one can permanently exclude all earlier ones: a completion containing an earlier reachable target can always schedule it first. Only the currently reachable choices are excluded in this way. A new candidate that becomes reachable later can still be selected. The final branch may spend a spare gate on any reachable helper. This covers every permitted order, including using an input or intermediate any number of times.

A subspace cut rejects an overfull prefix and forbids further entries in a saturated flat. On a completed candidate set the rank sum must be at least 27. At equality a doubled matrix of rank greater than one is impossible by the identity factorization through dimension three, and an invertible matrix is impossible by Tomar's Lemma 4.3. Different full covers may reach the same profile, especially with a helper. For each remaining profile enumerate spans of its occupied directions and look for a violated quotient bound. Every cut learned at a leaf is valid throughout its row. Passing a necessary bound cannot reject a genuine decomposition. [Exact enumeration](nine_walk.cpp) · [Rank bounds and Lemma 4.3](https://arxiv.org/html/2610.11823v1#S4)

| Doubled directions | Rows completely searched | Search nodes | Completed visits checked | Profiles surviving |
|---|---:|---:|---:|---:|
| 5 | 642 | 30,027,224 | 287,898 | 0 |
| 6 | 3,044 | 92,918,348 | 1,148,309 | 0 |

The completed visits include repeated paths. The statement proved is emptiness, independent of how such paths are counted. A complete solution with fewer than nine gates would also pass these searches, using at most the same helper budget. All three faces therefore require at least ten gates each. The additive cost of reversing the third face contributes 23−9=14, giving 44. The proof uses the binary quotient bounds and the doubled-direction enumeration. It does not require the eight-gate centroid calculation. [Five-direction row log](nine-walk-five.txt) · [Six-direction row log](nine-walk-six.txt)

## Checks and reproduction

An independent small-instance specification first chooses each subset of possible targets and then closes it under all permitted XORs, trying each possible helper. Across 1,992 comparison instances it matches the chronological program on all 36,333 feasible target subsets, including 2,547 needing the helper. For an actual positive control, independently expand the published 55-addition circuit over the binary field and verify all 729 tensor coefficients. The full search recognizes each of its three prescribed target lists and permits one helper each at budgets 13, 14 and 14. The witnesses and row logs can be regenerated locally.

```sh
g++ -O3 -std=c++17 nine_grid.cpp -o nine-grid
g++ -O3 -std=c++17 nine_refine.cpp -o nine-refine
g++ -O3 -std=c++17 nine_walk.cpp -o nine-walk
./nine-grid five
./nine-grid six
./nine-refine five
./nine-refine six
./nine-walk five 0 642 five
./nine-walk six 0 3044 six
g++ -O3 -std=c++17 audit_nine_walk.cpp -o audit-nine
./audit-nine
python3 -B known_face_control.py
g++ -O3 -std=c++17 audit_known_face.cpp -o audit-known
./audit-known
```

Use a GNU C++17 standard library for the bit-set iteration functions. The two orbit files are under profiles, and quotient-dense.bin and conflicting-flats.txt can be reconstructed using the [eight-gate proof](README.md). The 54-addition decision still requires ruling out circuits sharing 40 gates among the three faces. For example, the budgets 13,13,14 survive the lower bound.
