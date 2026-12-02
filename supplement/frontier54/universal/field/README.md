# Coordinate components in any 23-product matrix multiplication formula

For multiplication of two 3-by-3 matrices in standard coordinates, **every bilinear algorithm using exactly 23 nonzero products needs at least 35 additions over every field**, including the complex numbers. If one of the three transposed nine-input stages uses only six additions, the other two need at least eight each, giving 36. These results allow arbitrary field scalars for free. The best published upper bound is 55 ordinary additions. The argument below is independent of any catalogue or starting decomposition. The lower bound of 35 leaves the global optimum open. [Known 55 algorithm](https://arxiv.org/abs/2607.28676)

## Additions and coordinate partitions

For a decomposition with $r$ nonzero simple summands, write $c_A,c_B,c_C$ for the minimum costs of the three linear maps taking nine coordinates to the $r$ factors, with the last map transposed to input orientation. The ordinary cost is $C=c_A+c_B+c_C+r-9$. Matrix multiplication is concise in all three modes, and every summand has a nonzero output vector, as required for transposition. We allow unrestricted reuse of every input or computed value during the add/subtract straight-line program. [Linear-circuit transposition](https://www.cs.ubc.ca/sites/default/files/tr/1986/TR-86-17.pdf)

Take the weakly connected components of one such linear circuit. At the outset the nine input cells are separate. A binary gate can merge at most two existing components. Each factor direction belongs to the coordinate span of a single final component. Therefore a component containing $s$ inputs costs at least $s-1$ additions. If a face is partitioned into sets $S_i$ of cells, the product count is at least the sum of the tensor ranks restricted to those sets. Indeed, projecting onto $S_i$ keeps only the terms assigned to it. This argument uses the support imposed by the *given circuit* and does not presume a tensor-rank direct-sum principle.

The same argument applies to several faces simultaneously. A product term is assigned to one box of their coordinate partitions. The sum of the ranks of the separate box tensors is a lower bound on the number of products in the given presentation. In cyclic coordinates the 27 classical terms have indices $(ij,jk,ki)$. Any box retains exactly the triples consistent with its chosen sets of cells.

## A large coordinate component on each face

For $S$ a set of cells, write $R(S)$ for the tensor rank of multiplying a matrix supported on $S$ by a dense 3-by-3 matrix. If row $i$ contains any nonzero symbol, its three output slices are independent, and they all vanish when the variables in that row are set to zero. Substitution eliminates three products while preserving multiplication on the other rows after this restriction. The transposed statement applies to columns. If a row or column contains a single edge $e$, this proves $R(S)=3+R(S\setminus\{e\})$, since computing the three products for $e$ separately gives the reverse inequality. In particular every bipartite forest has rank exactly three times its number of edges.

Among cyclic cores of at most six edges, a four-cycle is a 2-by-2 matrix times a 2-by-3 matrix, requiring 11 products. A six-edge core is a 2-by-3 rectangle, its transpose, or a six-cycle. The first two require 15. In a six-cycle each of the three columns occupies two rows. Project the three output rows to two using a matrix with columns $(1,0),(0,1),(1,1)$. On each available row pair this projection is invertible, even in characteristic two. The projected first matrix can therefore be an arbitrary 2-by-3 matrix, giving rank at least 15. Use Alekseyev's arbitrary-field theorem for 11 and Tsyganov–Parkina–Samsonov–Rakhuba's Theorem 1 at $m=3$ for 15. The original Hopcroft–Kerr lower-bound argument alone would only justify the binary/integer use of these numbers. [Alekseyev](https://doi.org/10.1016/0196-6774(85)90019-7) · [Tsyganov et al.](https://arxiv.org/abs/2609.22054) · [Hopcroft and Kerr](https://ecommons.cornell.edu/entities/publication/32e40873-9d35-4fdc-83d5-837e820f8b6f)

Two edge-disjoint cycles cannot occur in separate parts of a partition of the nine cells. Two four-cycles share at least one cell since two two-element row sets intersect, as do their column sets. Two cycles of total length at least ten do not fit. Thus a partition with no part larger than six saves at most three of the 27 ordinary products. A 23-product algorithm must connect at least seven input cells on every face.

Seven cells with two holes in one row have rank at least 18, by eliminating that row's three outputs and retaining a dense 2-by-3 input. The same holds in one column. If the holes are in distinct rows and columns, eliminate a deficient row. The two remaining rows have five edges and rank 14 by the leaf rule and the four-cycle. Thus the seven-cell restriction has rank at least 17. With eight cells, eliminate the row containing the hole to obtain $3+15=18$. Enumerating the 21,147 set partitions gives precisely 45 disconnected partitions not excluded at rank 23.

| Component sizes | Possible labeled partitions | Remaining two-hole positions |
|---|---:|---|
| 8 + 1 | 9 | One omitted cell |
| 7 + 2 | 18 | Different rows and different columns |
| 7 + 1 + 1 | 18 | Different rows and different columns |

The second column counts candidates allowed by these rank lower bounds. Existence of an algorithm with a particular partition requires further conditions. [Coordinate enumeration](coordinate.json)

## A seven-cell component forces the other faces to be connected

For two disconnected faces there are $45^2=2,025$ labeled cases. The product lower bounds are as follows. The 81 cases remaining at 23 products all have size 8 + 1 on both faces. The result holds for any pair of faces by cyclic permutation and reversal.

| Certified lower bound on products | 22 | 23 | 24 | 25 |
|---|---:|---:|---:|---:|
| Pairs of partitions | 27 | 54 | 1,080 | 864 |

Three elementary lower bounds for a box implement the enumeration.

1. The slices on the active cells of each mode are linearly independent, because each pair of coordinates in the two other modes identifies at most one triangle. If the mode has $d$ active slices, eliminate all but a selected slice by substitution. Each of its $k$ monomials survives on a diagonal submatrix of size $k$ with a common nonzero coefficient, irrespective of the added multiples of other slices. The resulting lower bound is $d-1+k$.
2. Choose any slice in mode $i$ and let $D$ be its support on a different mode $j$. One may eliminate all independent mode-$i$ slices entirely supported in $D$, then set the mode-$j$ coordinates in $D$ to zero. Adding the eliminated count to the bound for the remaining box gives a valid recursive bound. If a box is already a one-face restriction, use the preceding sparse-matrix bounds as well.
3. For the four remaining orbits with a seven-cell component, a substitution reducing their central 17-triangle box to ordinary 2-by-2 multiplication raises its lower bound from 13 to 14. The ten other ordinary products lie in boxes whose ranks sum to ten. Explicit pivot positions and independent formal checks cover all four cases. [Substitution certificates](pair-refined.json) · [Symbolic audit and 2,025 labels](audit.json)

For a coordinate proof of the last bound, permute the axes so that both input matrices have zeros at $(1,2)$ and $(2,1)$. The 17 surviving triangles compute all nine entries of their product. First eliminate $a_{22},a_{32}$ using two products. The other five entries of $A$ remain independent coordinates, and the eliminated entries can be arbitrary linear forms in them. Restricting $B$ temporarily to its third row shows that $C_{12},C_{21},C_{22},C_{23},C_{32}$ still have five independent pivots. They are

$$a_{13}b_{32},\quad a_{23}b_{31},\quad a_{23}b_{32},\quad a_{23}b_{33},\quad a_{33}b_{32}.$$

Eliminate those five output slices, retaining the other four. Now set $a_{23}=0$ and $b_{22}=b_{23}=b_{32}=0$. Every contribution to the deleted output slices vanishes identically for any values substituted for $a_{22},a_{32}$. The four remaining outputs give the full 2-by-2 product on indices $\{1,3\}$. Its rank is 7, so the 17-triangle tensor has rank at least $2+5+7=14$. This proof works over every field. [Arbitrary-field matrix multiplication rank](https://arxiv.org/abs/2609.22054) · [Original 2-by-2 lower bound](https://doi.org/10.1016/0024-3795(71)90009-7)

## Consequence for circuit size

With $r=23$, each face costs at least six gates. A six-gate face necessarily has component sizes 7 + 1 + 1. All eight-gate lower bounds for the other connected faces follow by counting the eight merges needed to connect nine inputs. Thus if a six-gate face exists, $C\ge 14+6+8+8=36$. Otherwise all three faces have at least seven gates and $C\ge 14+7+7+7=35$.

These arguments separately give the following bounds in case the number of nonzero products is smaller. Bläser's general lower bound on tensor rank ensures $r\ge19$.

| Nonzero products $r$ | 19 | 20 | 21 | 22 | 23 |
|---|---:|---:|---:|---:|---:|
| Additions certified here | 34 | 35 | 35 | 34 | 35 |

At 19 or 20, the smallest product bound for a disconnected face exceeds $r$, so every face costs at least eight. At 21, a disconnected face must have size 8 + 1 and every pair of disconnected faces needs at least 22 products. At 22, every face costs at least seven. The single bound for *at most* 23 active products is consequently 34. A computation with 23 genuinely nonzero terms has the stronger bound of 35. [Bläser, 2003](https://doi.org/10.1016/S0885-064X(02)00007-9)

The possible cost of 35 at $r=23$ requires three seven-gate faces, each with one isolated input cell and one component joining the other eight. Whether three such stages can occur is unproved. The attempted stronger coordinate substitution tests on the surviving single-cell configurations have been kept. The selected Koszul flattenings supplied no stronger bound for the two central examples. [Single-cell tests](three-singletons.json) · [Koszul results](koszul-control.json)

## A coefficient normal form at the 54 threshold

Choose the directed graph of each face circuit and the wire used for each factor of each product. Gates realizing scalar multiples of a single operand can be discarded. In a circuit with $g$ binary additions and $t$ weak components, the underlying undirected multigraph has $9+g$ vertices and $2g$ edges, including any parallel operand edges. Its number of independent cycles is $g+t-9$. Choose a spanning tree in each component. Conjugating each wire by a nonzero scalar changes an edge coefficient $w_{uv}$ to $s_vw_{uv}/s_u$. Along a forest all transformed edge coefficients can equal one: pick $s$ at an arbitrary root and propagate along the unique paths. This introduces one scalar per source coordinate and one per chosen output wire. The latter can be absorbed into the 23 term weights.

After normalization, each entry of a circuit's matrix is a polynomial in its remaining edge weights, equal to a sum of directed-path weights. In a forest that entry is zero or one. At ordinary cost at most 54 an $r=23$ formula spends at most 40 additions on the three input-oriented circuits. The preceding partition result gives at most six weak components in total. If any face has three components, the other faces are connected. Otherwise there are at most two per face. Hence at most $40+6-27=19$ independent **gate coefficients** are needed over any field. If all three faces are connected, at most 16 suffice. The 23 term weights are additional variables. A potential 35-addition formula has three forests and no remaining gate coefficients.

There is an exact way to remove the 27 source scalings as variables. Let $M$ be the sum of the normalized simple tensors with 23 nonzero term weights. Its 702 off-support coordinates must vanish. For fixed normalized gates these are ordinary **linear equations in the 23 term weights**. Denote the 27 remaining coordinates by $D_{ijk}=M_{(ij),(jk),(ki)}$ and require each to be nonzero. The original multiplication tensor can be restored by nonzero scalings on individual input coordinates precisely when $D_{ijk}=a_{ij}b_{jk}c_{ki}$. On this nonzero set the following eight quartic equations are necessary and sufficient, using indices $0,1,2$.

$$D_{ijk}D_{i00}D_{0j0}D_{00k}=D_{ij0}D_{i0k}D_{0jk}D_{000}, \qquad i,j,k\in\{1,2\}.$$

Necessity follows by cancellation. Sufficiency follows directly by setting $a_{ij}=D_{ij0}$, $b_{jk}=D_{0jk}/D_{0j0}$ and $c_{ki}=D_{i0k}D_{000}/(D_{i00}D_{00k})$. These formulas reconstruct every boundary entry automatically, and the eight equations reconstruct every remaining entry. Applying the reciprocal coordinate scalings and absorbing the term weights gives an ordinary bilinear algorithm on the chosen topology. Thus the equations are sufficient as well as necessary in the free-scalar model. The word quartic refers to the diagonal values and, for fixed gate parameters, to the product weights.

The exact test applied independent rational conjugations to every wire of the 55-addition control, normalized 5, 6 and 6 remaining edge coefficients on its three connected faces, verified all 702 vanishing and 27 nonzero coordinates, and recovered every diagonal entry. Changing one entry rejected the control. This test calibrates the reduction and does not enumerate the much larger family of 54-addition graph topologies. [Rational positive and negative controls](torus-control.json)

## Repetitions at a hypothetical 54

If $d_i$ is the number of distinct factor directions on face $i$, $s_i$ the number of standard axes among them, and $h_i=c_i-(d_i-s_i)$, put $\delta=\sum_i(23-d_i)$ and $\mu=\sum_i(9-s_i)$. Each $h_i$ is nonnegative, since a gate introduces at most one new direction. Then $C=56-\delta+\mu+\sum_i h_i$. A 54-addition formula therefore needs at least $2+\mu+\sum_i h_i$ repeated directions counted with multiplicity. A claim of at least five repetitions by this identity requires a further lower bound of three on the sum of missing axes and helpers.

For example, the checked integer scheme with identifier `3x3x3_m23_82f2f91a2500a3a40fbb7a1aee254809fb84c047_ZT` has all nine axes and 23 different directions on each face, so $\mu=\delta=0$. On each face the 14 nonaxis forms cannot be constructed using just other required directions, even with free field scalars. In the signed integer model each face also fails with a single helper. This example rules out assumptions of missing coordinate axes or repetitions purely from having 23 products. [Pinned public dataset](https://github.com/dronperminov/rank23_3x3_dataset/tree/500c2942cf213d8506a9be76118d3c8d06ba5c05)

## Sources and verification

Probert's additive-symmetry approach is earlier work. Bshouty later extended the 15-addition result at **2-by-2 and seven products** to arbitrary fields. The rectangular product rank ingredients and the method of tensor substitution are also prior work. We did not identify the specific two-face exclusion above, or this particular universal rank-23 additive bound, in the checked primary sources. Historical priority and third-party proof review remain open. [Probert](https://doi.org/10.1137/0205016) · [Bshouty](https://doi.org/10.1016/0020-0190(95)00176-X) · [Recent exact 55 and binary catalogue](https://arxiv.org/html/2610.27451v1)

The local originals are [Probert's thesis](sources/probert-1973.pdf), SHA-256 `06d380695e43b5537f0c2f8a7d16a890f324039ed7099ee8ccdc70f6e29b3724`, and [the September 2026 rectangular result, v1](sources/tsyg-hse-2026.pdf), SHA-256 `16734b9488f72250c96e81938ef14c8103126f4bd2e5aa4eebf5f1edbe7749c1`. Kalorkoti studies reuse restrictions on quadratic algorithms and counts total arithmetic operations, with a different model from the unrestricted additive circuits here. [Kalorkoti](https://doi.org/10.1137/S0097539793251761)

The principal computations require Python 3.10 or later and its standard library. The optional Koszul check also uses NumPy.

```sh
python3 -B coordinate.py
python3 -B flags.py
python3 -B refine.py
python3 -B audit.py
python3 -B torus.py
python3 -B koszul.py
```

The symbolic checker expands the coefficient of every protected pivot as a polynomial in independent formal substitution coefficients. Each pivot is a constant one with zeros in all other eliminated slices. The checker then expands every coefficient in the final dense rectangular tensor. An independent enumeration of all 21,147 partitions and all 2,025 admissible two-face labels verifies the table without assuming a numerical choice for any scalar.
