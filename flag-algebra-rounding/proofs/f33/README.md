# Theorem 3.6. The inducibility of F₃₃

These files reproduce the finite calculations for the twelve-class construction, the upper bound, equality and cut-distance stability in Section 3.2 of *Flag Algebras, Codex, and an Expensive Workstation*. The target has edges 01, 02, 04, 05, 12 and 15. Vertex 3 is isolated. Let J be the disjoint union of a paw and an isolated vertex. Deleting vertex 3 leaves the complement of J.

## Running the checks

Use 64-bit Linux or macOS with Python 3.10 or later, NumPy, GNU g++ with C++17, OpenMP and 128-bit integers, and the GMP development headers and library. The five-vertex check requires 64-bit `long`. Keep Python and C++ assertions enabled. Allow at least 1 GB of temporary space. The verification runs offline without an SDP solver.

From this directory run

~~~sh
python3 -B verify.py --threads 4
~~~

The [driver](verify.py) checks [SHA256SUMS](SHA256SUMS), expands the certificate data in a temporary directory and runs all four stages. The last line of a successful full run is `PASS F33 all`. The `--threads` option controls the OpenMP host and interval checks. The independent template checks also run several Python jobs in parallel. Set `CXX` to select the GNU compiler if it is not called `g++`.

Use `--part` for a single stage.

| Command | What it checks |
| --- | --- |
| `python3 -B verify.py --part flags` | All 23 eight-vertex inequalities, including 18 that also use a marked vertex. |
| `python3 -B verify.py --part estimates` | Degree ranges, the middle bipartition, separation of middle and low vertices, and weighted estimates. |
| `python3 -B verify.py --part template` | The twelve classes, the five-vertex bound, the optimum and the local estimates. |
| `python3 -B verify.py --part final` | The last two marked inequalities, the low-degree edge and path estimates, and all 1,000 interval slices. |

## Guide to the files

* [degree](degree) contains the degree exclusions and the four-cycle inequalities. The [shared checker](audit.cpp) uses [12,346 eight-vertex graphs](hosts.g6) covering all 2²⁸ labelings. The two formats for h4 and s6 use [audit4.cpp](degree/audit4.cpp) and [auditseed.cpp](degree/auditseed.cpp). The [output digests](degree/output.sha256) check the initial rows against their original evaluations.
* [middle](middle) contains seven marked inequalities and the pair comparisons that give a bipartition. [separation](separation) contains the three refinements and the checks for removing edges between the middle and low sets. The [assignment table](separation/ml/roles.txt) is input to [roles.py](separation/ml/roles.py). The [estimates](estimates) directory supplies the common-neighbor and matrix bounds used here and in the final step.
* [template](template) verifies the reduction to a balanced complete bipartite middle set and the bounds for the other classes. The [direct count](template/AA/previous/base/direct.py) uses all twelve classes. The [polynomial calculation](template/AA/previous/base/verify.py) bounds the same optimum to 40 decimal places. The [weighted check](template/AA/previous/weighted/weighted.py) regenerates all five-vertex certificate slacks and verifies that the density of the five-vertex component plus 27/125 times that of F₃₃ is at most 5/32. It uses the GMP implementation from the [paw verification](../paw-isolate) with the certificate data supplied for F₃₃. The new slacks must agree byte for byte with the supplied list.
* [final](final) includes the two marked inequalities Ha with coefficient 174 and Lz with coefficient 1533, in millionths. The earlier [Ha](separation/Ha) uses 185. Each marked check enumerates 5,096 types and passes 156 six-vertex coefficients to the eight-vertex check. The [last comparison](final/all/verify.cpp) uses directed integer bounds and corrects square roots by integer comparisons. The count of 236,727,205 terminal boxes includes infeasible boxes discarded early.

The programs verify finite inequalities. The graphon arguments using these inequalities, the equality analysis and the compactness argument are mathematical parts of the proof.
