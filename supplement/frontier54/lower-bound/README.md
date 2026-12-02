# Rank 23 and the universal 54-addition question

2 December 2026. We derive necessary conditions on every length-23 decomposition of the standard 3×3 matrix multiplication tensor over F₂. The field-independent rank-minimization reformulation below also applies in characteristic zero. The results here stop short of proving that 55 additions are necessary.

## What was already known

Robert Probert's thesis reports Kirkpatrick's additive lower bound $(m+p-1)(n-1)$ for $m\times n$ by $n\times p$ multiplication, which gives 10 at size three. Probert proves 15 for the separate problem of 2×2 multiplication with at most seven products. Stapleton's 2025 report describes the minimum at size three and rank 23 as open. The 2026 result of Karunaratne and Idamekorala proves 55 for a particular set of oriented factors. Sidebottom excludes 54 in a specified catalog by binary orbit enumeration. Among the primary sources checked through 2 December 2026 we did not find an explicit additive lower bound of 38 or higher covering every binary rank-23 decomposition. The bound 38 below is a short consequence of Tomar's previously proved quotient bounds. Its derivation does not establish historical priority. [Probert, §§1, 4–5](https://cs.uwaterloo.ca/research/tr/1973/CS-73-27.pdf) · [Probert's journal article](https://doi.org/10.1137/0205016) · [Stapleton, p. 3](https://arxiv.org/pdf/2508.03857#page=3) · [Karunaratne and Idamekorala, §1](https://arxiv.org/html/2607.28676v1#S1) · [Sidebottom, §§6, 9](https://arxiv.org/html/2610.27451v1#S9) · [Tomar](https://arxiv.org/html/2610.11823v1)

## A connected factor configuration on every face

Let $A=\mathbb F_2^{3\times3}$ be a factor space, $T$ the cyclic multiplication tensor, and $R(S)$ the tensor rank after quotienting the A factor by a subspace $S$. A term with its first factor in $S$ vanishes. Therefore at most $23-R(S)$ first factors, counting repetitions, can occur in $S$. The three faces are interchangeable. The tensor has flattening rank nine in each face, so the first factors span $A$.

The space $A$ has **8,283,458 subspaces**. Tomar's unconditional generator table has **8,283,457 records**, one for each proper subspace. The independent audit decodes every key as nine packed rows, checks the reduced row echelon conditions, sorts both 64-bit parts of all keys to rule out duplicates and compares the dimensions with the Gaussian binomial counts. Dimensions zero through nine have respectively 1, 511, 43,435, 788,035, 3,309,747, 3,309,747, 788,035, 43,435, 511 and 1 subspaces. The sole missing key represents $A$ itself, for which $R(A)=0$. The record for the zero subspace stores the earlier bound 20, and Tomar's full theorem gives $R(0)=23$. The table below covers every subspace in dimensions one through eight. [Pinned record layout](https://github.com/tejasvi/rank333-f2/blob/ecc17abf9983c6b3f94d538a0374131e548f548a/cpp/include/common.h) · [Pinned data](https://raw.githubusercontent.com/tejasvi/rank333-f2/ecc17abf9983c6b3f94d538a0374131e548f548a/data/tables/tab_C3eD.bin.zst) · [Generating recipes](https://github.com/tejasvi/rank333-f2/blob/ecc17abf9983c6b3f94d538a0374131e548f548a/data/RECIPE.txt) · [Independent completeness audit](table-audit.json)

| Dimension of S | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum recorded lower bound | 21 | 18 | 15 | 14 | 11 | 9 | 6 | 3 |

**Proposition 1.** The vector matroid of the 23 first factors of every length-23 binary decomposition is connected. If $A=X\oplus Y$ is a nontrivial direct sum, at least one first factor lies outside $X\cup Y$.

If all factors lie in $X\cup Y$, a term surviving quotient by $X$ is killed by quotient by $Y$, and conversely. Thus $R(X)+R(Y)\le23$. For complementary dimensions the table gives 24, 24, 24 or 25, all impossible.

**Corollary.** From any chosen nine input basis directions, a binary linear circuit for any face uses at least eight additions. Initially the nine source coordinates lie in separate components. Each gate merges at most two components, and its output is supported on the source coordinates of a single resulting component. With at most seven gates all factor targets lie in two complementary coordinate subspaces. Proposition 1 excludes this. The transposition theorem adds 14 to the sum of the three nine-input costs. Thus every length-23 binary scheme in the ordinary three-stage model takes at least 38 additions. Every ordinary integer straight-line scheme with 23 products reduces to a binary scheme with at most its original addition count. Tomar's rank theorem ensures that loss of a product is impossible in this reduction. The same argument applies when all circuit coefficients admit specialization into F₂. Arbitrary complex coefficients are outside the reduction. [Transposition theorem](https://www.cs.ubc.ca/sites/default/files/tr/1986/TR-86-17.pdf)

**Coordinate cut refinement.** For a set of cells $S$, count terms whose first factors touch both $S$ and its complement. The restrictions to the two corresponding input supports have at least their recorded ranks in active terms. Adding counts gives 23 plus the number crossing the cut. The resulting lower bounds for $|S|\le4$, with complementary sets supplying the remaining cases, are below.

| Size of S | Number of cuts for each certified minimum crossing count |
|---|---|
| 1 | 9 cuts require 1 |
| 2 | 18 require 1, 18 require 2 |
| 3 | 6 require 1, 78 require 3 |
| 4 | 54 require 3, 72 require 4 |

Since each projective point can be used in at most two products, a single terminal gate carrying all crossings can only bridge a $1+8$ or $2+7$ partition or a $3+6$ partition whose three cells are a full row or column. The classes carrying three required crossings or more cannot arise this way.

## A balanced separation has no slack

**Proposition 2.** Suppose all first factors are in $X\cup Y$, where $X+Y=A$, the intersection is one-dimensional, and both spaces have dimension at least four. Then $R(X)+R(Y)=23$. The shared line carries zero first factors. The two induced quotient decompositions are rank-minimal.

For dimensions four and six, the lower bounds sum to at least $14+9=23$. For five and five, the only smaller recorded possibility is $11+11$. The complete scan of all 3,309,747 five-dimensional spaces extracts the 49 distinct RREF keys with recorded lower bound 11. Independently, every plane in $\mathbb F_2^3$ is the kernel of one of the seven nonzero linear functionals, each defining a different plane. For all 49 ordered pairs of such planes $P,Q$, the script computes the RREF key of $(P\otimes Q)^\perp$. It tests that these keys are distinct and that their set equals the scan result. The group $\mathrm{GL}_3(\mathbb F_2)\times\mathrm{GL}_3(\mathbb F_2)$ is transitive on ordered choices of a plane in each factor, so the 49 keys form a single orbit. Exhaustiveness follows independently from the equality of the two complete sets. Any two rectangles meet at a nonzero simple vector, since two planes in dimension three intersect in at least a line. Their annihilators cannot span $A$. Consequently every admissible dimension-five pair has lower bounds summing to at least 23. [All dimensions and the 49-space check](separators.json)

If $k$ terms have first factor in $X\cap Y$, the two projected decompositions together use $23-k$ terms. The lower bound 23 now forces $k=0$ and equality in both projected ranks.

## An eight-gate tree case that can be excluded

**Proposition 3.** A face of a length-23 F₂ scheme cannot use eight additions if every input or computed wire is used as an operand of at most one later addition. A wire may feed any number of the 23 products.

Because all inputs must be connected, such a circuit is a full binary addition tree on nine labeled input leaves. Attach a tenth leaf to its root as a parity terminal. Its 17 edges are exactly the available wire directions. Give each edge a weight from 0 to 2 counting its occurrences among the 23 products. The cap 2 is the one-dimensional row of Tomar's table.

Selecting a subset $Q$ of ten terminals defines a linear input subspace. If $Q$ contains the parity leaf, every assignment on its other leaves is allowed. Otherwise the assignment on those leaves must have even parity. All other leaves are zero. A wire outside the minimal subtree connecting $Q$ is then zero, since removing its edge leaves all selected terminals on one side. The sum of the edge weights on that subtree is at least the quotient rank of the resulting input restriction. Its annihilator is spanned by the unit coordinates outside $Q$ and, if the parity terminal is absent, by the indicator of the input leaves in $Q$. We extracted these 1,024 bounds exactly.

For an edge, the Steiner subtrees on the terminals on its two sides are disjoint and miss the edge itself. Subtracting their lower bounds from 23 gives another upper bound on that edge's weight. For every binary input matrix $D$, the induced contraction of $T$ has rank $3\operatorname{rank}(D)$. Thus the weights on the edges evaluating to one must also total at least this rank. The program exhausts integer weights satisfying these necessary inequalities and total weight 23.

| Check | Count |
|---|---:|
| Rooted labeled binary trees before pruning, $15!!$ | 2,027,025 |
| Passing all single-edge tests | 28,242 |
| Representatives after row/column permutations and transpose | 414 |
| Remaining labeled trees rejected by a restriction exceeding its edge capacities | 24,336 |
| Remaining labeled trees rejected by exhaustive possible deficits | 3,906 |
| Surviving labeled trees | 0 |

The proof allows arbitrary reuse of a computed linear form by products. It does require that a wire feed at most one later addition. For instance, computing $x_1+x_2$ and $x_1+x_3$ uses a connected two-gate circuit with repeated use of $x_1$. Its supports overlap, and it is outside this tree enumeration. Ordinary circuits with arbitrary fan-out still satisfy Propositions 1 and 2.

## A reduction over arbitrary fields

Let $L$ be the set of projective directions available from a fixed circuit on its first face, including the inputs. Choose one representative vector for each. With the two remaining faces unconstrained, the least possible product count is the following minimum.

$$
  \min\left\{\sum_{u\in L}\mathrm{rank}(M_u):
               T=\sum_{u\in L}u\otimes M_u,\quad M_u\in K^{9\times9}\right\}.
$$

To prove the inequality from a decomposition, group all terms with the same first-factor direction into $M_u$. In the reverse direction, decompose each $M_u$ into exactly its matrix rank many simple matrices. Eliminating the nine matrices at the input directions leaves one 9×9 matrix per non-input wire. This reformulation is exact over any field, including characteristic zero. It does not constrain the costs on the other two faces.

For a read-once face tree with nonzero scalar gate weights, rescale its wires and individual input coordinates so that every internal gate is a sum. In the preceding formula the sum of term matrices along the ancestors of a leaf is then a fixed nonzero scalar multiple of the corresponding multiplication slice. Introduce a matrix state at each tree node by summing ancestor matrices, with zero state outside the root. The product count becomes the sum of matrix ranks of adjacent state differences. Minimizing this sum is an exact rank-metric Steiner-tree problem for that fixed topology with the leaf states fixed. Over F₂ all scalings are one. This formulation does not use Tomar's table.

## Repeated projective factors in a 54-addition circuit

For each of the three nine-input linear circuits, let $d_i$ count the distinct projective factor directions and let $s_i$ count the standard matrix-unit directions among them. Let $c_i$ be its addition count, and put $h_i=c_i-(d_i-s_i)$. Each required non-input direction must be created by some gate, so $h_i\ge0$. Free nonzero scalings are allowed in this lower bound. Put $\delta=\sum_i(23-d_i)$, $\mu=\sum_i(9-s_i)$ and $h=\sum_i h_i$. Transposition gives the exact accounting identity

$$
C=14+\sum_i c_i=56-\delta+\mu+h.
$$

Thus any standard-basis scheme costing at most 54 requires $\delta\ge2+\mu+h$. At $\delta=2$ it must use all 27 unit directions and every gate must create a required direction. The sorted triple of nine-input costs is then $(12,14,14)$ or $(13,13,14)$. In the binary case each repeated projective direction occurs exactly twice by the one-dimensional quotient bound. Two terms cannot share directions in two faces, since they would combine into one term and give a decomposition of length 22. Consequently the two mandatory coincidences at $\delta=2$ reduce, by relabeling terms and faces, to three patterns. On one face the two pairs are disjoint. On two faces the pairs either meet in one term or are disjoint.

## At most six rank-one contractions can use three products

This result applies to every field and every 23-term decomposition with nonzero factors. Let $U_t,V_t,W_t$ be its coefficient matrices in cyclic index order. For each pair of projective column vectors $p,q$ consider the scalar output $p^T A B q$. Call the pair tight when exactly three of the 23 coefficient evaluations $q^T W_t p$ are nonzero.

The matrix of this bilinear form on the two nine-dimensional inputs has rank three. Its column and row spaces are respectively $p\otimes K^3$ and $K^3\otimes q$. In a sum of just three active simple terms these are precisely the spaces spanned by the three active $U_t$ and $V_t$. Every active $U_t$ and $V_t$ therefore has matrix rank one. Its column in $U_t$ determines the projective $p$ uniquely and its row in $V_t$ determines $q$. The triples of active product indices belonging to different tight pairs are disjoint.

On each face at most 20 of the 23 factors have matrix rank one. To see this, split the row and column indices of $U_t$ and use the $27\times27$ flattening of Yang et al. Its sum is a permutation matrix and the contribution of each term has rank $\operatorname{rank}(U_t)$. Thus the sum of the 23 ranks is at least 27. If at least 21 of them were one, equality with 21 rank-one and two invertible matrices would be the only possibility. At equality at most one factor can be invertible, by the saturation identity of Yang et al. Their multiplication identity uses sums, products and transposes and the same argument applies over every field. For an explicit check, factor $U_t=X_tY_t^T$ at its matrix rank. Equality makes the 27 split columns and rows dual bases. In cyclic index order their pairing is $Y_s^T V_tW_sX_t$, the identity block for $s=t$ and zero otherwise. If $U_t$ is invertible its diagonal pairing forces $V_t$ and $W_t$ invertible. Two such indices give an invertible off-diagonal block, a contradiction. [Yang et al., §5, especially Proposition 5.3](https://arxiv.org/html/2609.18722v1#S5)

Each tight pair consumes three different rank-one factors, so there are at most $\lfloor20/3\rfloor=6$ tight pairs among **all** projective choices of $p,q$. Also each individual $p$ is incident with at most two tight $q$, and each $q$ with at most two tight $p$. Otherwise nine terms would have $U_t$ in $p\otimes K^3$ (or $V_t$ in $K^3\otimes q$). Quotienting by that three-dimensional space would give a scheme of length at most 14 for $\langle2,3,3\rangle$, whose rank is at least 15 over every field. In any choice of row and column bases, at least three of the nine ordinary output entries therefore have at least four active products in their prescribed expansions. Sharing linear intermediates can reduce their joint addition count. [Tsyganov et al., Theorem 1](https://arxiv.org/abs/2609.22054)

For a given rational scheme the argument also gives a finite exact enumeration over all projective choices. Group the product indices for which both $U_t,V_t$ have matrix rank one by the column of $U_t$ and the row of $V_t$. A group of size at least three supplies a candidate $(p,q)$. Count its nonzero evaluations $q^T W_s p$ over **every** index $s$ to determine whether it is tight. The script tested all three cyclic orientations of every scheme in the pinned Perminov collection, over the rationals. Of the 186,087 faces, exactly 30,062, 60,793, 65,245, 25,511, 4,219 and 257 had respectively zero, one, two, three, four and five tight pairs. The result file gives five explicit pairs and their disjoint active triples for a scheme attaining five. The universal maximum over rational schemes is consequently either five or six. [Exact histogram and witness](tight-slices.json) · [Perminov's dataset](https://arxiv.org/abs/2611.31155)

## Two chosen circuits give a relative generalized Hamming weight

Suppose a standard-basis binary 54-addition algorithm exists. Let $a,b,c$ be the three nine-input circuit costs after output transposition. By cyclic symmetry and transposition, take $a,b$ to be the two smallest. Then $a+b+c\le40$ and $a+b\le26$. The two circuits offer sets of at most $9+a$ and $9+b$ available directions, including the source entries. Their possible product dictionary therefore contains at most $(9+a)(9+b)\le22^2=484$ different simple matrices in the 81-dimensional space $A\otimes B$.

Let $E$ denote the matrix of these dictionary columns, let $V$ be the nine-dimensional span of the required output slices of matrix multiplication, and put $C=E^{-1}(V)$ and $C_0=\ker E$. The dictionary contains all coordinate products, so $\dim(C/C_0)=9$. For a subset $S$ of dictionary indices, the dimension of $\mathrm{span}(E_S)\cap V$ is the difference of the ranks of $E_S$ and of its image in $(A\otimes B)/V$. Equivalently it is the difference of the dimensions of $C$ and $C_0$ shortened to $S$. Thus the smallest number of dictionary products from which all nine slices can be reconstructed is exactly the ninth relative generalized Hamming weight of $(C,C_0)$. This is the usual definition by supports of subcodes, here applied to fixed factor circuits. [Relative generalized Hamming weights](https://epubs.siam.org/doi/10.1137/090770254) · [Rank-one spans in bilinear algorithms](https://epubs.siam.org/doi/10.1137/0208037)

Over F₂ the global rank theorem ensures that every 23-product realization uses 23 independent dictionary columns. Hence a 23-element candidate $S$ is feasible in the product layer exactly when $E_S$ has rank 23 and its projected columns have rank 14. The coordinates of the nine slices in these 23 columns then determine the third factor map uniquely. Its linear-circuit cost still has to meet the budget. The test recovers the nine published $\mathrm{cn122}$ output coefficient rows after reduction modulo two, and removing any one of its 23 columns loses the full slice span. The two cheapest faces of this 55-addition control need 27 integer gates together. Completeness at 54 still requires enumerating eligible pairs of input circuits or finding a general lower bound for these relative weights.

## A fresh 13+13-gate dictionary tested at 23 products

We constructed two signed circuits without a 3×3 catalog seed. Each starts with the five input sums or differences for Strassen's 2×2 algorithm on the upper-left block. Eight further gates connect the remaining matrix entries and introduce a second rank-two direction. Each circuit computes 13 distinct non-unit directions, so the 22 directions per side give 484 distinct binary product columns. With 26 input gates in total these circuits meet the input cost necessary for the 54-addition search.

The 484 products admit no subset of size 23 spanning all nine output slices. On either face there are twenty rank-one directions and two rank-two directions. Each direction may occur at most twice in a length-23 binary decomposition, by Tomar's quotient bound. For the two rank-two directions this leaves nine possible multiplicity pairs. For eight pairs the sum of all 23 matrix ranks is at most 26, which fails the flattening bound. The pair $(2,2)$ would sum to exactly 27.

At saturation a direction $U=XY^T$ of rank $r$ can occur at most $\lfloor3/r\rfloor$ times, over any field. Absorb each nonzero scale into a second factor so that the repeated first factors all equal $U$. With $m$ occurrences, take the vertical stack of the $r\times3$ matrices $Y^TV_t$ and the horizontal concatenation of the $3\times r$ matrices $W_s X$ for the same indices. Their product is the $mr\times mr$ identity by the diagonal and off-diagonal pairings in the saturation proof above. It factors through a space of dimension three, so $mr\le3$. The remaining profile repeats a rank-two direction twice and violates this bound. This argument applies to any binary input dictionary whose only available directions of matrix rank greater than one are at most two rank-two directions. For the fixed pair, 23 products are impossible even when the other two face costs are unrestricted.

As a positive check, the seven Strassen products and 19 ordinary products outside its block yield a 26-product realization inside the dictionaries. The script verifies all 729 ordinary matrix tensor coefficients over the integers. Among its $\binom{26}{23}=2,600$ subsets of size 23, direct computation of the projected rank recovers a six-dimensional part of the nine-dimensional output space in 2,188 cases, a seven-dimensional part in 407, and an eight-dimensional part in five. The profile argument covers all other choices from the 484 products as well. The resulting product minimum for binary and integer coefficients lies between 24 and 26. The witness provides a product upper bound. Its output addition cost was not minimized. [Gates, signed witness and exclusion certificate](synthetic-dictionary.json)

## Reproduction

With Python 3.10 or later, run the following from this directory. Extracting the source needs python-zstandard or libzstd. The optional independent table-completeness audit also uses NumPy. The tree calculation only needs the standard library and the supplied compact JSON.

```text
python extract_terminal_ranks.py
python audit_table.py
python separations.py
python tree_bound.py
python dictionary_check.py
python synthetic_dictionary.py
python tight_slices.py
```

The compressed source is 15,076,076 bytes with SHA-256 `d1318331553642d3822a746d23be85017254b44573621a87db4c1c61c90b2d27`. Its expanded SHA-256 is `349056a0ea869130d63d33cb4604f8e25d599c3623f0cf166a3926d3ae0b54f8`. The generators reproduce `terminal-ranks.json`, `separators.json`, `tree-results.json` and `dictionary-control.json`.

An unrestricted 55-addition lower bound remains open. In the ordinary integer model, a 54-addition counterexample would reduce to a binary rank-23 scheme with three nine-input face circuits having at most 40 gates in total, each using at least eight. The known 55-addition construction has face costs 13, 14 and 14 over the integers. Extending the tree exclusion to unrestricted fan-out and coupling the three faces are distinct remaining steps.
