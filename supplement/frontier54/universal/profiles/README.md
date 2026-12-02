# Repeated factors in an arbitrary length-23 binary matrix multiplication decomposition

For every decomposition of the binary $3\times3$ multiplication tensor into 23 nonzero products, **on each of the three faces at most six projective directions occur twice**. Therefore each face has at least 17 distinct factor directions. This is a finite computer-assisted result about arbitrary decompositions, including ones absent from all published catalogs. Its proof uses the substitution bounds of Tomar and predecessors. The semi-independent checks and file formats are described below.

This bound on repeated directions also holds for integral rank-23 schemes when comparing their factors over the rationals. Reduction modulo two preserves all 23 nonzero products because the binary tensor rank is 23. Any two projectively equal integer factors with nonzero reductions have identical reductions: the coprime numerator and denominator of their scalar ratio must both be odd. Distinct integral directions can coalesce in the binary specialization, so the original number of repetitions is at most the binary bound. Arbitrary rational or complex coefficients may lack such a specialization.

The two-element field identifies points with nonzero matrices. Write $D$ for the directions used twice and $E$ for the directions used once on a chosen face. Tomar's lower bound 21 for the quotient by any point implies multiplicity at most two. For every subspace $S$ of the nine-dimensional input factor space,

$$
  2|D\cap S|+|E\cap S|+R(S)\le 23.
$$

Here $R(S)$ is the rank of the quotient tensor; the program substitutes its certified lower bound. These inequalities depend only on the first face. Tomar's conclusion that all 22 factors must be distinct in a hypothetical length-22 decomposition is specific to that length. His rank-profile and line-lifting exclusions made under further length-22 hypotheses were not used. [Tomar, §§2–5](https://arxiv.org/html/2610.11823v1) · [Yang et al., §§4–5](https://arxiv.org/html/2609.18722v1) · [Pinned quotient table](https://raw.githubusercontent.com/tejasvi/rank333-f2/ecc17abf9983c6b3f94d538a0374131e548f548a/data/tables/tab_C3eD.bin.zst)

## Enumeration on one face

For each subset $J$ of an assigned set of directions, the sum of its prescribed multiplicities plus the table value at $\mathrm{span}(J)$ must be at most 23. The program checks every such subset. Every rejection directly uses a certified lower bound at the tested span. These necessary tests suffice for the exclusions proved here. The published table is independently checked to cover all 8,283,457 proper subspaces once. The full subspace is supplied with quotient rank zero. [Table coverage](../../lower-bound/table-audit.json)

For the doubled points alone there are 32,928 admissible unordered pairs in ten orbits under $A\mapsto PAQ$ and transpose. The search anchors a pair with the smallest orbit index present in the target. It visits the remaining matrices in increasing order and requires every subset containing each new point to pass the quotient inequality. Among images by the group fixing the anchor setwise and the chosen remaining matrices pointwise, the next point must be its smallest image. To see completeness, consider a lexicographically least ordered extension of the anchored pair. If a symmetry fixing its prefix maps its next matrix to a smaller one, sorting the image extension gives a lexicographically smaller extension. The complete union of the ten pair orbits is checked point by point against all unordered pairs. The Python orbit reduction uses all $2\cdot168^2$ transformations and exact sorted matrix tuples.

There is no ten-element $D$ passing these tests. The potential doubled sets at sizes six, seven, eight and nine have respectively 200, 238, 210 and 88 full-group representatives. The five-point file has 156. A line of a representative file lists its row-major binary matrices as nine-bit integers, with $A_{ij}$ at bit $3i+j$ for zero-based $i,j$. Every eight- or nine-point candidate consists of linearly independent matrices of matrix rank one.

An independent Python audit starts from the three possible one-point matrix ranks. It takes *every* allowable one-point extension of each representative at size $k-1$, checking all smaller subsets by its own row reduction, and matches each resulting exact labeled tuple against images of the claimed representatives at size $k$. The numbers of distinct labeled extensions at sizes two through ten were 673, 854, 1,229, 1,374, 1,527, 1,748, 1,306, 500 and zero. These counts refer to extensions of one representative per parent orbit. The final number is zero before any orbit reduction at size ten. [Independent extension audit](orbit-audit.json)

For each representative $D$ with $k\in\{7,8,9\}$, we then choose all $23-2k$ singletons. The program checks the inequalities for every subset of $D\cup E$ as each singleton is added. It also uses the ordinary contraction bounds for all 511 nonzero input matrices $H$. Every such contraction is a $9\times9$ matrix of rank $3\,\mathrm{rank}(H)$. The number of active terms must reach that rank. The matrix-rank sum of all first factors must be at least 27 by the split flattening. At equality an invertible factor forces a decomposition of length 25, by Tomar's Lemma 4.3. Also a repeated factor of matrix rank at least two is excluded at equality by the repeated-direction saturation identity. [Split flattening and saturation](https://arxiv.org/html/2610.11823v1#S4) · [Repeated-direction identity](../../lower-bound/README.md)

| Doubled directions | Orbits of doubled sets | Full profiles tested by the final tensor filters | Profiles retained |
|---:|---:|---:|---:|
| 9 | 88 | 63 | 0 |
| 8 | 210 | 2,892 | 0 |
| 7 | 238 | 2,482 | 0 |

At seven the last enumeration already prunes branches whose maximum attainable rank sum violates the preceding conditions. At eight and nine every full quotient-feasible profile was generated and the rank-sum test subsequently rejected all of them. Counts of full profiles fix an orbit representative for $D$ and may include several profiles related by its stabilizer.

## Tensor constraints for a fixed first face

Use cyclic coefficients $U_{ij},V_{jk},W_{ki}$ and write $P_t$ for the allowed column directions of $V_t$ and $Q_t$ for the allowed row directions of $W_t$. Each is a subspace of the physical three-dimensional space. Initially both are unrestricted. A contraction at input $H$ has active mask $I_H=\{t:\langle H,U_t\rangle=1\}$. Whenever $|I_H|=3\,\mathrm{rank}(H)$, the active simple terms form a minimum-rank expansion. Their left and right factors lie in its column and row spaces. Thus each active $P_t$ can be intersected with $\mathrm{row}(H)$ and $Q_t$ with $\mathrm{col}(H)$.

The same equality argument applies to $L=\mathrm{span}(H,J)$. Write $s_t=(\langle H,U_t\rangle,\langle J,U_t\rangle)$ and $I=I_H\cup I_J$. The flattening with $V$ on one side has rank $3\dim(\mathrm{row}(H)+\mathrm{row}(J))$. This follows by splitting the free middle coordinate $k$ into three independent copies of the map $x\mapsto(Hx,Jx)$. If $|I|$ equals this value, each active $V_t$ is restricted to the sum of the row spaces. Each of the three middle-coordinate sections $q$ of $W_t$ also satisfies

$$
  (Hx,Jx)=(s_{t,1}q,s_{t,2}q)\quad\text{for some }x\in\mathbb F_2^3.
$$

The analogous condition for the $W$ flattening uses $H^T,J^T$ and restricts the sections of $V_t$. All 43,435 two-dimensional input subspaces are tested. Finally, quotienting the physical first-index space of $V$ by $K_B$ and the physical last-index space of $W$ by $K_C$ restricts the contraction to the map induced from $H$ on $K_B^\perp$ modulo $K_C$. Its rank again carries the factor three. The only possible active terms have $P_t\not\subseteq K_B$, $Q_t\not\subseteq K_C$. If their number equals the required rank, the left and right factors must fall in the preimages of the known column and row spaces. Intersect the allowed spaces and repeat until stable. When the total count of available terms is too small for the corresponding rectangular tensor, the profile is also rejected. The lower bounds used here are the exact one-row or one-column flattenings, 11 for $\langle2,2,3\rangle$, 15 for $\langle2,3,3\rangle$ and 23 for the full binary tensor. The former rectangular bounds also follow by quotienting the first face by the annihilator of a $2\times2$ or $2\times3$ coordinate rectangle in the same source table.

At seven duplicates the two-input-subspace equalities rejected 2,135 profiles. The other 347 were rejected by single contractions and the two physical quotients (311 incompatible spaces, 20 rectangular lower bounds, 16 projected single-contraction bounds). The extra linear span test on all eligible $U_t\otimes V_t\otimes W_t$ is coded but was not needed for this count. [Final rejection counts](proof-seven.txt)

As a positive control, 65 integral algorithms from the pinned collection were first checked against all 729 tensor coefficients modulo two. The projection and propagation verifier accepted all 195 cyclic first-face lists. A separate implementation of singleton completion indexed inequalities by all 8,283,458 original subspaces, rather than generating spans at each search step. It returned the same 2,482 profiles at seven. [Control definitions](positive.json) · [Positive results](positive-verified.txt) · [Independent singleton enumeration](fast-seven-log.txt)

All 63 nine-double profiles have rank sum 23. The 2,892 eight-double profiles have rank sums 23, 24, 25 and 26 with frequencies 813, 1,511, 522 and 46. Thus both of these cases already violate the elementary rank-sum bound of 27. At seven, 2,176, 300 and six profiles reach rank sums 27, 28 and 29 respectively after the rank pruning. The independently generated seven-double profile files have identical SHA-256 47e2b573ed9a53c5d30608b9b6c6505d3859af3f020faec8fef6a6db701b2ac3. [Summary certificate](universal-certificate.json)

## Six-double boundary

For six doubled directions, 11 different singleton directions must be chosen. After checking each potential singleton with every subset of the doubled directions, the 200 orbits have domains of 12 through 126 singletons. The unpruned count for the largest domain is $\binom{126}{11}=2,031,659,407,077,300$. The shape file identifies all 200 cases by six actual nine-bit matrices, their rank profiles, the number of singleton candidates, the raw number of eleven-element subsets and the status of the exhaustive search. [Per-orbit data and workload](six-shapes.json) · [Completed and pending case IDs](six-progress.json)

Two extra rules are used at this boundary. At a contraction of rank $r$ with exactly $r+1$ active simple terms, Sylvester's inequality implies that either the active left factors or the active right factors span exactly $r$ dimensions. Branch on these alternatives, intersecting the relevant allowed spaces with the known row or column space. This is applied to unprojected contractions, where all the indicated terms genuinely remain active. Three-dimensional input subspaces give the same compound-vector constraint as the two-dimensional case, now with a triple $(H_1x,H_2x,H_3x)$. A one-face flattening after input restriction has rank at most nine. The three-dimensional restrictions that can attain this rank with at most nine active terms belong to the 10,157 six-dimensional annihilators with recorded quotient lower bound nine. The additional verifier inspects these annihilators. The extended tests also accept all 195 verified positive profiles. [Extended positive controls](positive-three.txt)

The complete six-double exclusions are recorded separately from pilot runs on unfinished orbits. The per-orbit cutoff runner records computation time and the absence of completion when its timer expires. Only fully enumerated orbits contribute to the combined profile check. The remaining cases keep the universal maximum between four and six. [Six-double tensor checks](six-completed-proof.txt)

The final 2 December checkpoint excludes **170 of the 200 doubled-set orbits**. After the occupation and rank-sum filters, the verifier rejected all **71,799** full first-face profiles sent to the tensor tests for these orbits. The two-dimensional input restrictions rejected 53,811 cases, three-dimensional restrictions 450, and the near-equality disjunction 390. The 17,148 other rejections came from incompatibility of first-order factor spaces, insufficient terms for rectangular restrictions, or insufficient rank under projected contractions. In the ranges of 12–35, 36–45, 46–70, 71–100 and 101–126 candidate singletons, the numbers of completely excluded orbits were respectively 72/72, 47/47, 44/44, 5/27 and 2/10. The 30 unfinished orbits all have more than 70 singleton candidates. A separate 22-second-per-orbit trial completed one of the 31 unfinished cases it attempted. A dedicated run on the 126-candidate orbit exceeded 17 minutes without exhausting it. The long-running searches were stopped after the last verified completed-orbit boundary. These measurements do not yet give a reliable full-run time. [Individual case IDs, raw sizes and timed measurements](six-shapes.json)

Some bounded runs enable an additional pencil test during first-face enumeration. On an input plane the projected first direction takes one of three nonzero values $\sigma$. At flattening equality, the independent vectors on the $V$ side lie in $\sum_{\sigma\in J}P_\sigma\otimes K^3$ for any subset of signatures $J$. Their partners lie in $\sum_{\sigma\in J}(\sigma\otimes Q_\sigma)\otimes K^3$. Thus the number of terms with a signature in $J$ is bounded by the dimensions of both spaces. The transposed flattening provides two corresponding bounds. The code tries all integer counts of the three signatures consistent with the known doubled points, the singleton domain and the total count required at equality. If every possibility fails, the total active count must rise by one. If an individual signature can accept no singleton at equality, selecting a singleton of that signature also precludes equality. These tests were checked against all 501 relevant equality cases among the 195 positive profiles. The optional stronger enumeration also compares each partial prefix with every image under the stabilizer of the doubled set. A lexicographically least complete extension must have a prefix which is no larger than its transformed prefix. [Pencil control](pencil-control.txt)

## Scope and reproducibility

The initial observation was that the 43,715 integral schemes of the pinned Perminov catalog have at most four repeated directions in each binary face. Among 131,145 cyclic faces, 561 attain four. The largest joint sum observed is nine. These catalog data serve as controls and do not enter the exhaustive proof above. [Catalog histogram and witness](catalog-control.json) · [Perminov](https://arxiv.org/abs/2611.31155)

The core C++ programs require C++17 and support little-endian hosts. Python prepares the tables from the pinned 15 MB archive in the preceding research directory. NumPy is required by the dense indexing and independent orbit reduction. The dense table is 8,283,458 bytes with SHA-256 810114850af22268f032ea3ac9ad2b0b8acb24a331ae68a2ff0b068d81cd8cde. Its raw source SHA-256 is 349056a0ea869130d63d33cb4604f8e25d599c3623f0cf166a3926d3ae0b54f8. The compact doubled-span filter contains 274,351 entries.

~~~sh
python prepare.py
python pack_table.py
g++ -O3 -std=c++17 double_search.cpp -o double_search
g++ -O3 -std=c++17 complete.cpp -o complete
g++ -O3 -std=c++17 propagate.cpp -o propagate
./double_search 10
./double_search 9 candidates-nine.txt
./double_search 8 candidates-eight.txt
./double_search 7 candidates-seven.txt
python orbits.py nine eight seven
./complete orbits-nine.txt --complete -1 profiles-nine.txt
./complete orbits-eight.txt --complete -1 profiles-eight.txt
./complete orbits-seven.txt --rank -1 profiles-seven.txt
./propagate profiles-nine.txt
./propagate profiles-eight.txt
./propagate profiles-seven.txt
~~~

For the independent checks, compile the alternative enumerator and run the following. The first three one-point-extension lists must also be generated with the previous program to reproduce the full orbit induction. For a six-double orbit with ordered ID $i$, use $i$ and $i+1$ as the first and exclusive last index. The order file maps these IDs to the lines of the canonical six-double orbit file.

~~~sh
./double_search 3 candidates-three.txt
./double_search 4 candidates-four.txt
./double_search 5 candidates-five.txt
./double_search 6 candidates-six.txt
python orbits.py three four five six
python orbit_audit.py
g++ -O3 -march=native -std=c++17 fast_complete.cpp -o fast_frontier
./fast_frontier orbits-seven.txt 0 238 fast-seven.txt
python positive.py
./propagate positive-profiles.txt positive-three-kept.txt --three
python verify_summary.py
./complete orbits-six.txt > singles-six.txt
python order_six.py
./fast_frontier six-increasing.txt 0 1 one-six-profile.txt --stabilizer
./propagate one-six-profile.txt one-six-unrefuted.txt --three
~~~
