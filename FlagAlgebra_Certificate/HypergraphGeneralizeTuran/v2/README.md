# Generalized Turán problems for 3-uniform hypergraphs

This directory contains source code and finite certificates for the survey. [index.csv](index.csv) maps Table 1 entries and five additional inequalities to their checkers. `03.03`, for example, means row 03, column 03. Read the first column as text to retain leading and trailing zeros.

## Reproduce the checks

Use a 64-bit Unix environment with Python 3.10 or newer (including lzma), Bash, and GNU g++ with C++17, OpenMP and 128-bit integer support. Some checkers use GNU headers. Both `g++` and `python3` must be on PATH. On macOS, make sure `g++` selects GCC with OpenMP. Leave assertions enabled and use an executable temporary directory. No SDP solver, SageMath installation or network access is needed after downloading the files.

```sh
git clone --depth 1 --filter=blob:none --sparse https://github.com/xliu2022/xliu2022.github.io.git
cd xliu2022.github.io
git sparse-checkout set FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2
cd FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2
python3 -IB templates.py
python3 -IB verify.py R01
```

Run `python3 -IB verify.py` for all twelve groups or give one or more group names, for example `python3 -IB verify.py R03 Flags`. The launcher verifies SHA-256 for the selected archives and the template script, runs the latter, and unpacks each group in a fresh temporary directory. It stops on failure. A complete successful replay ends with `PASS all selected finite checks`. For an independent check of all files run `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`.

For source inspection, each archive under [checks](checks) has a single top-level directory. To run just one matrix certificate from a fresh working directory with the archive available, use

```sh
tar -xJf checks/Flags.tar.xz
cd Flags
bash run.sh K43_S4.json.xz
```

The full runs can be CPU and memory intensive. The seven-vertex matrix checks can spend several minutes on exact elimination before printing a result. Set `OMP_NUM_THREADS` to control parallelism in the OpenMP checks. The launcher defaults to four threads. To keep intermediate files for study, unpack a group manually in a new directory and run `bash run.sh` inside it.

## Coverage

| Group | Contents |
| --- | --- |
| [templates.py](templates.py) | Exact homomorphism counts, design and plane constructions, and rational examples for unbalanced lower bounds |
| [Flags](checks/Flags.tar.xz) | 30 rational matrix certificates on six or seven vertices, with a Python and C++ checker |
| [R01](checks/R01.tar.xz) | The six- and seven-point designs with independent pair neighborhoods |
| [R02](checks/R02.tar.xz) | Third moments, tripartitions and exceptional local configurations |
| [R03](checks/R03.tar.xz) | Cyclic construction for the tetrahedron, Fano and order-three projective plane checks |
| [R04](checks/R04.tar.xz) | Plane constructions, five-cycle counts and the recursive semi-bipartite suspension |
| [Cone](checks/Cone.tar.xz) | Four-cliques in links under the two restrictions in entry 16.10 |
| [R06](checks/R06.tar.xz) | Higher semi-bipartite moments and projective plane moments and cycles |
| [H6](checks/H6.tar.xz) | Recursive six-point construction, global inequalities and local estimates |
| [R08](checks/R08.tar.xz) | Four- and five-class constructions, fourth moments and the recursive seven-point example |
| [R09](checks/R09.tar.xz) | Bipartite cycle counts and the algebraic correction for entry 13.04 |
| [R15](checks/R15.tar.xz) | Nine earlier upper bounds, including the preliminary bound for 11.06 |
| [R18](checks/R18.tar.xz) | Tetrahedra in J₅-free triple systems (11.06). Finite checks for the exact density 18/91, equality, stability and the large-order recurrence |

The columns in the template output are edge, S2, S3, S4, K43m, K43, K53, C53m, C53, J4, in that order. S denotes a star with a common pair. J denotes a suspension. K43 and K53 denote the complete 3-graphs on four and five vertices, C53 is the tight five-cycle, and m indicates deletion of one edge. F32 and F33 are the two forbidden configurations in the survey. K63mm is the six-clique with two triples sharing a pair deleted. The objective is the number of non-induced copies per vertex set of the target size. It may exceed one.

## Tetrahedra in J₅-free triple systems

For entry 11.06 run `python3 -IB verify.py R18`. This check is independent of the earlier upper bound in R15. It uses the nine points of the affine plane over the field of order three. Taking all noncollinear triples gives 54 four-sets with no three collinear. Iterating the balanced blowup gives $24 \cdot 54/(9^4-9)=18/91$.

* `Exact/gate.cpp` checks the seven-vertex inequality in integer arithmetic on 10,574,150 rows, including ties. It reads `Exact/h5c.cert`. The script `Exact/audit.py` checks the predictions for all 1,296 ordered quadruples with no three collinear. It also recomputes the tightest row and twelve other rows over all 5,040 orders.
* `Exact/plane.cpp`, `Exact/frontier.cpp`, `Exact/var.cpp` and `Exact/bounds.py` check the link conditions, repair estimates, variance inequality and constants in the stability argument. Stability uses the probability of an edge discrepancy under a coupling that allows splitting vertices.
* `Eventual/check.py` checks the finite estimates and all 512 choices of the larger classes in a nine-part split. The recurrence applies for $n \ge 280\,000\,000\,000$. It requires initial values below this threshold. The real bound $3(n^4-n)/364$ is attained exactly at powers of nine, starting with one vertex.

The proof uses induction on the support of a weighted triple system and a comparison of the gains and losses from correcting triples between classes. The computations check the finite inequalities used by this argument.

## Reading the certificates

The matrix data in Flags use compressed JSON arrays. The fields are the order, common denominator, numerator of the bound, list of host masks and matrix blocks. Each block specifies a root size, flag orbits and the upper triangle of an integer matrix. For zero-based vertices a < b < c, the triple bit is a + binom(b,2) + binom(c,3). The verifier checks positive semidefiniteness by exact elimination, recomputes the objective from the edge sets, checks every host orbit and compares the sum of the orbit sizes against an independent labeled enumeration. It does not deserialize Sage or Python objects. The original notebook collection is in the adjacent [script](../script) directory.

For C53mF32, identifying vertices 2 and 5 of 123,234,345,451 gives K43m. In a C53m-free graph each fixed ordered triple a,c,d has at most one completion b with abc,bcd,bda present. Thus K43m has density zero, and the limiting host calculation may omit it. This reduction is specific to asymptotic claims. The J5F32 bounds also apply to J4F32 by inclusion.

The scope column of the index separates a direct upper inequality from the finite parts of a longer proof. The latter also require the analytic arguments in the paper or the corresponding structural derivations. A passing check alone does not establish a stability theorem, a finite-order threshold, or uniqueness. Numerical estimates without matching certificates and third-party computations cited only as literature are outside this collection.

