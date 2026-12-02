# Ten gates with at most four repeated directions

In a length-23 binary decomposition, let s be the number of faces on which at most four different directions occur twice. The cost in standard coordinates is at least **44+s**. For integer circuits the same statement uses s measured after reducing each face modulo two. The case s=3 gives **47 additions**. The unrestricted lower bound proved here remains 44.

Indeed, if k is at most three, the face must generate at least 23−k−9 >= 11 nonaxis directions. If k=4 and it uses ten gates, then all 19 available wires are distinct targets, all nine axes occur, and no helper is possible. The independent orbit induction gives 97 possible four-sets D. The grid and circuit enumeration in [the nine-gate proof](nine.md) applies with the ten-gate budget.

| Exhaustive stage for four doubled directions | Count |
|---|---:|
| Standard grid placements | 29,006 |
| After the initial 2,956 subspace tests | 20,069 |
| After testing every prescribed subset | 1,913 |
| After individual extensions and relaxed closure | 1,452 |
| Search nodes in the completed circuit enumeration | 512,680,448 |
| Visits reaching a completed target set | 1,045,707 |
| Candidate profiles passing all first-face tests | 8 |
| Profiles consistent with the other two faces | 0 |

The eight lists are [given explicitly](ten-profiles-four.txt). For each one there is a term whose second or third factor must vanish. The certificate gives that term, the face, and three input restrictions, each specified by a basis of at most three binary matrices. For one restriction with basis H1,...,Hd, the signature of term t is the vector of its d pairings with its first factor. Form the ordinary restricted multiplication tensor and flatten it with the second (or third) factor against the other two. When the number of active terms equals its matrix rank, every active factor on the isolated side belongs to the column space, and the Kronecker product of each signature with its partner on the other side belongs to the row space. The verifier builds these matrices directly from the 27 monomials of tr(ABC). For the indicated term, intersecting the possible nonzero factors across the three restrictions gives the empty set. Certificate checking requires the Python standard library and does not read the quotient table. A second program using physical row and column spaces also rejects all eight lists. [Eight certificates](ten-four-obstructions.json) · [Direct matrix verifier](ten_obstruction.py) · [Complete row log](ten-walk-four.txt)

```sh
./nine-grid four 10
./nine-refine four 10
./nine-walk four 0 1452 four 10
python3 -B ten_obstruction.py
```

The first three commands use the binaries compiled as in nine.md. To rediscover the short obstructions, use `python3 -B ten_obstruction.py --find` with NumPy. It tries dimensions one to three in the dual input space.

For k=5 or 6, ten gates allow one or two helpers respectively when all axes are wanted; each missing axis costs an additional mandatory nonaxis wire. These cases are still under investigation. No unconditional conclusion above assumes their nonexistence.

There is a limit to an argument that uses the same unconditional lower bound on each individual face. The known 55-addition algorithm has a face computable in 13 additions, so this strategy alone can give at most 14+3×13=53. Closing the gap at 55 requires a condition on the simultaneous occurrence of the three costs, or a direct decision of the 54-addition equations.
