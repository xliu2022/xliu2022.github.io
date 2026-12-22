# Turán densities of 4-uniform tight cycles and tight cycles minus one edge

Let $C_\ell^{(4)}$ have vertex set $\mathbb Z/\ell\mathbb Z$ and all cyclic intervals of length four as edges. Write $D_\ell$ for the 4-graph obtained by deleting any one edge. Containment is ordinary (non-induced).

The programs check the finite inequalities used in the following results. The lower bounds, the transfer from the base lengths to longer cycles, and the stability arguments use additional combinatorial reasoning.

| Forbidden 4-graph | Turán density | Verification target | Input certificates |
| --- | --- | --- | --- |
| $C_6^{(4)}$ | $1/2$ | [cycle-6](cycle-6) | `proof.dat` |
| $C_7^{(4)}$ | $1/2 \leq \pi(C_7^{(4)}) \leq 0.515235$ | [cycle-7](cycle-7) | `proof.dat` |
| $C_\ell^{(4)}$, $\ell\geq 9$ and $4\nmid\ell$ | $1/2$ | [cycles-long](cycles-long) | `squares.txt` |
| $D_7$ | $3/7$ | [minus-7](minus-7) | `ordinary.dat`, `cut.dat`, `root.dat`, `boxes.json` |
| $D_\ell$, odd $\ell\geq 9$ | $3/7$ | [minus-long](minus-long) | `degree.dat`, `cut.dat`, `root.dat`, `boxes.json` |

For the full seven-cycle the computation gives an upper bound only. The exact value remains open in this work.

## Running the checks

Use Bash, a 64-bit GNU C++ compiler with C++17, OpenMP and `__int128`, and either `sha256sum` or `shasum`. The two deleted-edge cases also require Python 3.10 or later with NumPy. No SDP solver or network connection is needed during verification.

To download just this directory from the repository, run

```bash
git clone --depth 1 --filter=blob:none --sparse https://github.com/xliu2022/xliu2022.github.io.git tight-cycle-checks
cd tight-cycle-checks
git sparse-checkout set flag-algebra-rounding/proofs/4-uniform-tight-cycles
cd flag-algebra-rounding/proofs/4-uniform-tight-cycles
```

From this directory, check the files and run all five calculations with

```bash
sha256sum -c SHA256SUMS
bash check.sh
```

On macOS, use `shasum -a 256 -c SHA256SUMS` and set `CXX` to the installed GNU compiler, for example `CXX=g++-14`. The Apple compiler named `g++` is usually Clang. The script accepts `CXXFLAGS` for additional compiler options and `PYTHON` for the Python executable. It defaults to eight OpenMP threads. The bit operations in [common/bitops.h](common/bitops.h) use BMI2 when enabled on x86-64 and a portable implementation otherwise.

To run just one calculation, pass its verification target to the script. For example, the following command checks the upper bound for the full seven-cycle.

```bash
OMP_NUM_THREADS=4 bash check.sh cycle-7
```

The script builds the programs in a temporary directory and removes it on exit. A successful run exits with status zero and prints `All requested checks passed.` The certificate comparisons use integers or rational arithmetic. Printed decimal approximations are for convenience.

## What to check in the output

[common/hosts.cpp](common/hosts.cpp) enumerates the 7,013,320 isomorphism classes of 4-graphs on seven vertices and regenerates the four host lists. The 35 possible edges are ordered by the increasing numerical values of their vertex masks, with vertex 0 in the least significant bit. Separate coverage checks try every link on a six-vertex base, with $2^{20}$ choices for the edges through the new vertex. The script checks the regenerated lists and the two tables of rooted maxima against [common/generated.sha256](common/generated.sha256). The long-cycle certificate uses its own enumeration.

* **Full six-cycle.** The permutation and root-set evaluations agree on all 1,175,070 scores. The four odd-bipartite classes attain $1/2$. All other scores are below $4999/10000$.
* **Full seven-cycle.** Both evaluations give the same 3,117,369 seven-vertex scores. The bound applies to the average over the eight seven-vertex faces of an eight-vertex graph. The two gluing checks in [verify8.cpp](cycle-7/verify8.cpp) and [recheck8.cpp](cycle-7/recheck8.cpp) use different enumerations. Both report zero violations of $515235/1000000$. The larger threshold in the individual face check is only an intermediate estimate.
* **Long cycles.** The 33 rows of `squares.txt` give one inequality for lengths 9, 10, 11 and 13. The union of the four sets of admissible hosts has 311,537 classes, seven with score zero. The largest negative score is $-52$. The second run uses `--all` to bypass isomorphism reduction of the extensions. Lengths 9, 10 and 11 suffice by the homomorphisms $C_{m+4}^{(4)}\to C_m^{(4)}$.
* **Cycles minus one edge.** There are 100,349 hosts for $D_7$ and 11,839 in the union for $D_9$ and $D_{11}$. The homomorphisms $D_{m+4}\to D_m$ cover all remaining odd lengths. Each calculation checks the $4+4$ inequality on 624,164,864 cases and reconstructs the rooted maxima from `root.dat`. The two Python verifiers check the multipliers in `boxes.json` by Bernstein coefficients and by rational interpolation. They cover 34 rectangles for $D_7$ and 40 for the longer odd cycles, with 204 and 240 control vectors, respectively.
