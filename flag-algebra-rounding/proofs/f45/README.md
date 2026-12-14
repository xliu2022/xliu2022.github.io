# The Schläfli construction for F₄₅

Theorem 3.6 concerns the four-cycle with a leaf at each of two adjacent vertices. For unrestricted graphs its inducibility is 345600/7174453. The unique extremal graphon is the iterated balanced blowup of the 27-vertex complement of the Schläfli graph. The stability conclusion allows o(n²) edge edits.

Run the following command from this directory with Python 3.10 or later, NumPy, SciPy, and assertions enabled.

~~~sh
python3 verify.py --threads 4
~~~

Use a 64-bit little-endian machine with C11 and C++17 compilers accessible as cc, c++ and g++. The compilers must support OpenMP, signed 128-bit integers and -ftrapv. Put nauty's geng on PATH. The checks run offline and create their own temporary directory. Allow 3 GiB of scratch space and 4 GiB of memory. The verifier needs neither SageMath nor an SDP solver. In the verification code all matrix products involving large coefficients use integer arithmetic. The positivity checks use fraction-free elimination.

Use --part followed by a name in the first column to rerun one stage. The default runs all four.

| Stage | Calculation | Main inputs |
| --- | --- | --- |
| seed | Reconstruct the labeling of the 27 vertices, the 25,920 copies, the 21 classes, the partition inequality on all 12,346 graphs on eight vertices, and the preliminary weight inequality. | [Partition](prior/certificates/coarse45) and [template](certificates/template.json) |
| ten | Generate all 274,668 graphs on nine vertices and 12,005,168 on ten. Check the upper bound and two penalty inequalities. Recompute all 540,232,560 induced eight-vertex subgraphs of the ten-vertex graphs. | [Upper bound](prior/certificates/upper45.json), [rational combinations](certificates/lifts/mix.json) and [bounds](certificates/bounds.json) |
| local | Check the gain from correcting pairs, the 5,486 orbits of the 27-bit adjacency patterns, the estimates for exceptional vertices and the hypotheses for recovering an exact first partition. | [Pair estimates](variational/certificates), [exceptional vertices](core-absorption/certificates/results.json) and [rooted estimates](rooted-weights/certificates/results.json) |
| weights | Check both counts for each of the 64 choices of representatives, the 19 positive definite matrices, all 145 coefficient orbits of the 906,192 monomials, and the final comparisons on a common set of vertices. | [Weights and sampling](weight-rigidity/certificates/bounds.json) and [matrix check](weight-rigidity/certificates/simplex-audit.json) |

The six roots are numbered 1, 9, 19, 0, 6, 2 in the zero-based order of [the adjacency matrix](prior/source/base45.txt). The first six positions are the a-vertices, the next six the b-vertices and the last fifteen the pairs in lexicographic order. Merge the six pairs of positions unresolved by the roots. For a new vertex, minimize the number of discrepancies with the roots, ignoring the diagonal and breaking ties by the smallest position. For two new vertices count an error only if the adjacency between their two classes is prescribed. If the two class sizes in the template are d and d', the estimator for the squared deviation of class proportions is the indicator of a common class minus (d+d')/27 plus 39/729. The factor 1/2 in the initial pair error converts an ordered probability to the unordered normalization. The later checks use the ordered error probability on the retained set.

The ten-vertex verifier averages the eight-vertex coefficients over all 45 deletions of two vertices and the nine-vertex coefficients over all ten single deletions. It uses the squares for two disjoint five-sets, then two rational combinations of modified eight-vertex matrices. Each combination is checked separately, including the direction of rounding. The penalties concern the 13 graphs listed in [the edge table](weight-rigidity/certificates/detector-edges.json) and a subfamily of two. The local second-moment calculation uses the bound for those two graphs directly. This suffices for a strictly positive gain. Its numerical slack therefore differs from the one obtained with the extra variational inequalities in the earlier note.

The weight calculation uses representatives of the 21 classes to assign positions in the 27-vertex graph. A second choice of representatives temporarily restricts the retained set to estimate the class proportions. The final comparisons return to the same 15 initial representatives. They simultaneously bound the discarded measure by 0.00030, the ordered error probability by 0.000620, and every deviation from 1/27 by 0.00745.

## Sources

The construction and conjecture are due to [Lluis Eriksson](https://airr.science/papers/ARR-2026-27A64C46KD9C49M9/versions/v1/). His [local estimates](https://airr.science/papers/ARR-2026-0Y4M6XHVND99W899/versions/v1/) and the associated [fixed version of his verification files](https://github.com/lluiseriksson/schlafli-f45-exact-inducibility/tree/5d395ba17181f5e01f7d9d8782b0b5704065f68e) are used in the local calculation. Both vendor directories retain the upstream MIT license, commit and file hashes. The graph numbers follow [Bodnár, Gao, León, Liu, Pikhurko and Sun](https://arxiv.org/abs/2606.00290v4). The earlier shared enumeration also records the F₇₄ kernel, used only to check the column order.

The distribution includes the computations used for the theorem. The preliminary searches, optional floating-point experiments and separate results on the limitations of relaxations are omitted.
