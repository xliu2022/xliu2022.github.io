# Theorem 3.4. The inducibility of F₄₀

The target has edges 01, 02, 04, 05, 13 and 45 on vertices 0 through 5. It is obtained from F₁₉ by joining two of the three leaves at its degree-four vertex.

The extremal construction starts with the weighted five-cycle for [F₁₉](../f19-23-67). Split every independent class into two equal cliques and leave the two cliques in a class nonadjacent. Keep all edges between consecutive classes. The optimum is
\(I(F_{40})=\tfrac34 I(F_{19})=0.06553643321361593749\ldots\).
For fixed total weights, each split into equal halves maximizes the probability of exactly one edge among three points in the class. The program checks that all induced copies have this form.

## Running the checks

Use Bash, gzip, Python 3.8 or later with assertions enabled, and a C++17 compiler with OpenMP, 128-bit integers and the GMP development headers (including `gmpxx.h`). From this directory run

```sh
OMP_NUM_THREADS=4 bash replay.sh
```

The script uses `g++` by default. Set `CXX` to the GNU compiler name if needed. For a nonstandard GMP installation, set `CPPFLAGS` and `LDFLAGS` to the include and library search flags. The script writes intermediate files to a temporary directory and removes it on exit. The final line should read `F40 integer checks passed.`

To verify the files separately, run `sha256sum -c SHA256SUMS` or `shasum -a 256 -c SHA256SUMS`.

## What the checks establish

* [prove.cpp](prove.cpp) subdivides the five-weight simplex after rotation and reflection. [local.py](local.py) verifies the 160 terms in the ten-clique count, local strict concavity, the density and the loss from unbalancing each pair of cliques.
* [close40.gz](close40.gz) contains 169 integer Gram factors and flag maps. [check.cpp](check.cpp) aggregates flag products over the 40,320 orders of each graph in [hosts.g6](hosts.g6). [audit.cpp](audit.cpp) computes them by a second enumeration and counts a fixed labeling of the target. Both use arbitrary-precision GMP arithmetic. Their integer scores must agree for each of the 12,346 eight-vertex graphs.
* [support.py](support.py) recognizes the 257 graphs realizable in the ten-clique construction. [anchor6.py](anchor6.py) tests partitions rooted at F₄₀. [anchor.py](anchor.py) tests partitions rooted at an induced five-cycle.
* [bridge.py](bridge.py) verifies coverage of all labeled graphs, the score comparison, the gap for the other 12,089 graphs and the bounds used to recover the partition. [root.py](root.py) bounds the 59,039 nonstandard Bernstein coefficients and checks the constants for correcting neighborhoods and pairs.

The eight-vertex upper bound alone is slightly above the construction value. The count 257 refers to graphs in the support of the construction. The exact upper bound, uniqueness and square-root stability use the analytic argument in addition to these finite calculations.

## Certificate format

The first integer is the number of blocks. Each block begins with the root order, the root mask, the factor dimension and the number of flag codes. Each flag code maps to one row of the following square integer matrix. The factor is scaled by \(2^{100}\), so the integer inner products have denominator \(2^{200}\). For \(i<j\), the bit of edge \(ij\) has index \(j(j-1)/2+i\). The flag code omits the root-root bits after keeping one extension and its roots.
