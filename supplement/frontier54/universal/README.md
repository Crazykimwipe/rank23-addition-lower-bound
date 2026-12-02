# An additive lower bound for all binary length-23 matrix multiplication schemes

2 December 2026. Consider the exact bilinear algorithm for ordinary multiplication of two 3-by-3 matrices. The coordinates at its input and output are the nine entries of each matrix. Count each binary linear addition or subtraction once. Allow any wire to be reused any number of times. A decomposition consists of 23 nonzero products of linear forms, followed by linear recombination. This note counts all three linear stages.

**Theorem.** Every such algorithm over the two-element field needs at least **44 additions**. The same lower bound holds for integer circuits with integer coefficients and operations that specialize into this field. Independently, with arbitrary coefficients over *any* field and free scalar multiplication, every algorithm with exactly 23 nonzero products needs at least **35 additions**. Below is a two-implementation proof of the intermediate bound 41. The stronger proof excludes all faces with up to nine gates by classifying repeated directions. These lower bounds apply to unknown decompositions as well as known ones. The known 55-addition integer algorithm is an upper bound. Whether 54 is possible remains open. [44-addition proof](nine.md) · [55 construction](https://arxiv.org/abs/2607.28676) · [Arbitrary-field proof](field/README.md)

## Binary quotient inequalities

Writing s for the number of faces with at most four doubled directions gives the finer binary lower bound **44+s**. The ten-gate calculation with four doubles leaves eight explicit first faces. Three small input restrictions eliminate each one. When s=3 this proves 47. [Ten-gate proof and certificates](ten.md)

Use cyclic coordinates for the tensor of the trilinear form tr(ABC). A face means the list of 23 first, second, or third factors, taken as outputs of a linear circuit with nine inputs. Let its directions be u and their multiplicities w(u). Write q(H) for a certified lower bound on the tensor rank after quotienting that face by H. Change of quotient kills every term with u in H. Thus

    sum of w(u) for u in H <= 23 - q(H).

The input is Tomar's table at commit ecc17abf9983c6b3f94d538a0374131e548f548a. Its compressed SHA-256 is d1318331553642d3822a746d23be85017254b44573621a87db4c1c61c90b2d27. The rank lower bound 23 at H = 0 comes from the full theorem. The full space has quotient rank zero. The minima in dimensions one through eight are 21, 18, 15, 14, 11, 9, 6, and 3. Every pair of complementary nonzero spaces has quotient lower bounds summing to at least 24. No face lies in their union, and w(u) is at most two. [Tomar](https://arxiv.org/abs/2610.11823) · [Pinned source](https://github.com/tejasvi/rank333-f2/tree/ecc17abf9983c6b3f94d538a0374131e548f548a) · [Previous rank and coverage checks](../lower-bound/README.md)

## Why an eight-gate circuit can be enumerated with unrestricted reuse

Start with the nine isolated source wires. A gate introduces one wire and can merge at most two source components. If two or more components remain, their coordinate spans give the forbidden complementary spaces. Thus eight gates would all merge previously disjoint components. In the undirected incidence graph, use one vertex for each of the 17 wires and each of the eight gates. Join a gate to its two operands and its output. This connected graph has 25 vertices and 24 edges and is a tree. A wire of arbitrarily high degree represents reuse.

Give each gate weight one and each wire weight zero. A centroid of this tree has at most four gates in each branch. To see this, repeatedly move to the neighbor lying in a branch of weight greater than four until there is no such branch. If a centroid is a wire with a four-gate branch, its neighbor in that branch is a gate centroid. A wire centroid with smaller branches is impossible, as follows.

Start with that wire t. A branch with m gates adds 2m wires. The m triangle relations, each of the form p+q+r=0, permit one new free coordinate per gate when the branch is grown out from t. Doing this on all branches gives nine formal free coordinates altogether. Mapping them to evaluated wires is onto the nine-dimensional input space, since all nine inputs occur. The map is consequently an isomorphism. All other branches together with t span a subspace of codimension m. If 1 <= m <= 3, quotienting this subspace requires at least 3m products by the dimension table. Only private directions of the branch can contribute. Different branches have disjoint private terms. Their total lower bound would be 3 times 8, exceeding 23.

At a gate centroid let x,y be the incoming wires and z=x+y its output. Its three arms have m1,m2,m3 gates with sum seven and each at most four. In a component at an incoming port there are 2m+1 wires of which m are outputs of gates in that arm. Thus it has m+1 original sources. In the outgoing arm the central output is one of these sources for the arm, leaving m original sources. No other dependency crosses the center. The nine cells consequently partition into A,B,C, of sizes m1+1,m2+1,m3. The incoming ports x,y are nonempty subset sums on A,B. The outgoing arm is generated from C and z. The spans of different arms intersect pairwise only at zero. There can still be a relation involving all three, namely x+y+z=0.

## Checking all multiplicities

For an arm with span L and with the other two arms spanning E, its term count n satisfies q(E) <= n <= 23-q(L). Each of the 590,835 labeled center assignments was tested, counting the two incoming arms without order. Requiring the three intervals to admit a sum of 23 leaves 7,422 labeled assignments in 131 orbits under row and column permutations and transpose. An independent enumeration begins with the port vectors, distributes the remaining cells to the three arms, and verifies both bounds for every surviving label. [Center audit](center-audit.json) · [Orbit representatives](middle-cases.txt)

For each arm on m+1 independent sources, enumerate every circuit of m mergers. One program splits on the last merger, allowing any wire computed on either side as its operand. A second program grows the circuits gate by gate in time order. On incoming arms the required port must be present. On the outgoing arm z is an input. The weighted choices for wires within an arm are integers 0, 1, or 2. For every local subspace S, at most 23-q(S) terms lie in S and at least q(E+S) terms must lie outside E+S on this arm. These necessary bounds also allow unused wires and points shared between multiple product occurrences.

Combine the three arm lists to make a total of 23. For each nonzero binary 3-by-3 matrix H, at least 3 rank(H) factors have nonzero pairing with H, since the contracted matrix has that rank. A further flattening gives sum w(u) rank(u) >= 27. At equality each u must satisfy w(u) rank(u) <= 3, by the three-dimensional identity factorization for repeated factors. [Rank-sum and saturation derivation](../lower-bound/README.md) · [Yang and coauthors](https://arxiv.org/abs/2609.18722)

| Check | Number remaining |
|---|---:|
| Center classes with nonempty lists on all three arms in the second check | 84 |
| Combinations of three weighted arms after total count and single contraction tests in the first check | 1,382,201 |
| After rank sum and multiplicity at equality | 96,522 |
| After quotient bounds on the complete weighted face | 0 |

The first program searches the subspaces spanned by occupied directions for a violated inequality. It records 180 witness subspaces across the run. The second program reads the published compressed table directly, represents a subspace by an explicit set of points, rebuilds the local circuits chronologically, enumerates *all* subspaces on each local arm, and tests the recorded witnesses. It rebuilds 20,092 requested distinct table keys, and obtains zero remaining weighted faces. The two programs share the published rank bounds and the mathematical reductions. They use independent implementations of the circuit and subspace calculations. This verifies the use of the external table; its original rank proof remains an input. [Cut witnesses](conflicting-flats.txt) · [First program](fanout.cpp) · [Independent checker](audit_fanout.cpp)

Every face therefore needs at least nine gates. The transposition principle takes an optimal 9-to-23 circuit for the third face to an optimal 23-to-9 output circuit at cost 14 additional gates. The face factors are nonzero and the tensor has full flattening rank in every mode. The resulting lower bound is 9+9+9+14=41. An integer circuit with 23 products specializes modulo two. It cannot lose a product, since the binary tensor has rank 23, and its number of additions cannot increase. Algorithms using nonintegral scalars without specialization to the binary field require a separate argument. [Transposition](https://www.cs.ubc.ca/sites/default/files/tr/1986/TR-86-17.pdf)

## The 54-addition instance

After output transposition the target budget is 40 additions shared by three faces. Cyclic permutation and transposing/reversing the three matrices realize any permutation of the three costs. A smaller budget can be padded to 40 with unused gates. The minimum of nine on each face leaves 21 ordered-by-size budget triples. The smallest two always sum to at most 26.

The bit-vector instance selects both earlier operands of each XOR gate and all 23 term wires on each face. It requires all 729 binary tensor coefficients. Sorting by the first two selected vectors is valid: identical choices on both faces would merge two products, which contradicts binary rank 23. Unused final gates pad each budget. The known integer algorithm reduced modulo two passed an independently evaluated 729-coefficient control at 55. Changing one requested coefficient with this witness fixed gave unsatisfiable. The unrestricted 54 instance returned **unknown, timeout after 150 seconds** with Z3 4.13.4. It supplies neither a new algorithm nor an optimality proof. [Model](all_circuits.py) · [Compressed SMT-LIB instance](all-54.smt2.gz) · [Solver log](synthesis.json)

An independent restriction on a binary face shows at most six directions used twice. A nine-gate face would have at most 18 distinct wires, so at least five of its directions would have to occur twice. If exactly five repeat, all nine input coordinates and all nine gate outputs occur. With six repeats at least eight of the original input coordinates occur. The linked enumeration of repeated directions uses all projective matrix bases. Coordinate gates in this note are charged only in the given standard grid. [Repeated factors and positive controls](profiles/README.md)

Applying the [nine-gate exclusion](nine.md) reduces the 54 decision from 21 to 14 budget triples. The strengthened instance requires distinct nonzero circuit wires, a maximum multiplicity of two, at most six doubled wires on every face, and an ascending order on adjacent independent active gates. Distinct padding is always possible: the wires contain all nine axes, so a proper set of nonzero wires of this size cannot be closed under nonzero pairwise sums. A minimum circuit can be topologically ordered by taking the smallest ready output at each step. These normalizations preserve a witness. With the last gate of each face unlocked, the 55 control was solved and independently expanded. The altered-coefficient negative control was rejected. The unrestricted 54 run again returned unknown after 240 seconds. [Stronger SMT-LIB](strong-54.smt2.gz) · [Result](synthesis-strong.json)

## Reproduction

Run these commands from this directory using Python 3.10+, NumPy, Zstandard, a C++17 compiler and Linux libdl. The binary source table is in the adjacent lower-bound directory. The C++ table reader expects a little-endian host. The direct audit can be run using the supplied marked restrictions, center list and witness list.

```sh
python3 -B separator_table.py
python3 -B dense_table.py
python3 -B middle_gates.py
python3 -B verify_centers.py
g++ -O3 -std=c++17 fanout.cpp -o fanout-exact
./fanout-exact
g++ -O3 -std=c++17 audit_fanout.cpp -ldl -o audit-fanout
./audit-fanout
python3 -B all_circuits.py --seconds 150
```

The last command separately needs z3-solver 4.13.4.0. The 55 upper bound and catalogue-specific additive optimality are prior results. The universal 44 exclusion, the arbitrary-field 35 proof and the doubled-direction census are local research results pending external review. The checked sources do not establish priority for these statements. [Existing catalogue result](https://arxiv.org/abs/2610.27451) · [Source survey for additive lower bounds](field/README.md)
