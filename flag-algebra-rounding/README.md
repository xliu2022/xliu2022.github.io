# Flag Algebras, Codex, and an Expensive Workstation

This directory contains the certificates, verification programs and input data for Xizhi Liu’s report and its earlier version, *Applications of flag algebras in extremal combinatorics*.

## Verification by theorem

The first column uses the numbering in the revised report. The second gives the section in the earlier version. Follow a problem link to see the files, or go to the [instructions](#getting-the-files). The [generalized Turán index](#checking-the-generalized-densities) matches the 36 numbered rows in Table 1 to their survey entries and verification programs.

For density certificates, the last two columns count configurations up to isomorphism and record how many give equality. In Theorem 7.8 the five-vertex count includes each allowed edge set for a representative of the link colorings. Counts within a row follow the order of the targets. A dash indicates that the checks use other inequalities or enumerations.

| Result | Earlier section | Problem and files | Vertices | Configurations | Tight |
| --- | --- | --- | ---: | ---: | ---: |
| 2.1 | 2.1 | [Five vertices spanning five edges](proofs/five) and [stability](proofs/stability) | 8 | 12,346 | 465 |
| 2.2 | 2.2 | Seven vertices spanning [five or seven edges](proofs/edge75-77) or [eight edges](proofs/edge78) | 8 | 12,346 | 88, 69, 40 |
| 3.1 | 3.1 | [A three-vertex path and two isolated vertices](proofs/p3isolates), [F₇₆](proofs/f76) | 8 | 12,346 | 37, 53 |
| 3.2 | 3.1 | [Triangle with two leaves H and F₁₈](proofs/f18) | 8 | 12,346 | 83, 236 |
| 3.2 | 3.1 | [F₃₉ and the butterfly](proofs/f39) | 7, 8 | 1,044, 12,346 | — |
| 3.2 | 3.1 | [F₅₂ and the degree gap](proofs/f52) | — | — | — |
| 3.2 | 3.1 | [F₆₆ and an induced path](proofs/f66) and the [joint inequality](proofs/p3isolates) | 8 | 12,346 | 0, 37 |
| 3.3 | 3.1 | [A paw and an isolated vertex, J](proofs/paw-isolate) | 8 | 12,346 | 99 |
| 3.3 | 3.1 | [A diamond and an edge, F₄₈](proofs/f48), partition inequality | 8 | 12,346 | 0 |
| 3.4 | 3.1 | [F₉, F₄₁, F₄₂](proofs/six) and [F₁₉](proofs/f19-23-67) | 8 | 12,346 | 25, 138, 278, 41 |
| 3.4 | — | [F₄₀ and the ten-clique construction](proofs/f40) | 8 | 12,346 | — |
| 3.5 | — | [F₆₃, a diamond with a pendant path](proofs/f63) | 7, 8, 9 | [Coverage](proofs/f63#what-the-programs-verify) | — |
| 3.6 | 3.2 | [F₁₁, F₂₀, F₅₇](proofs/six) and [F₂₃, F₆₇](proofs/f19-23-67) | 8 | 12,346 | 557, 557, 557, 303, 999 |
| 3.7 | — | [F₃₃, a twelve-class extremal graphon](proofs/f33) | 8 | [Coverage](proofs/f33#guide-to-the-files) | — |
| 3.8 | 3.3 | Recursive constructions for [F₂₂](proofs/f22), [F₂₆](proofs/f26), [F₃₄, F₆₂](proofs/f34-62), [F₄₇](proofs/f47) and [F₇₄](proofs/f74) | 8 | 12,346 | — |
| 3.9 | — | Undirected paths [P₇](proofs/paths/p7) and [P₈](proofs/paths/p8) | 8 and 10, 8 and 9 | [Coverage](proofs/paths#what-the-programs-check) | — |
| 3.10 | — | [P₆ = F₃₀ and the pentagonal prism](proofs/paths/p6) | 8 | 12,346 | — |
| 3.11 | — | [P₅ and the Johnson graph J(6,3)](proofs/paths/p5), [weight inequality](proofs/f44/global/weights) | 8 | 12,346 | — |
| 3.12 | — | [Upper bound for P₄](proofs/paths/p4) | 9–12 | [Coverage](proofs/paths#what-the-programs-check) | — |
| 3.13 | 3.3 | [F₂₉ and two iterated five-cycles](proofs/f29) | 8 | 12,346 | — |
| 3.14 | — | [F₄₄, the house and an isolated vertex](proofs/f44) | 7, 8 | 1,044, 12,346 | — |
| 3.15 | 3.3 | [F₄₅ and the complement of the Schläfli graph](proofs/f45) | 8, 9, 10 | 12,346, 274,668, 12,005,168 | — |
| 3.16 | — | [F₄₆ and the line graph of K₈](proofs/f46) | 8, 9 | [Coverage](proofs/f46#what-the-programs-verify) | — |
| 3.17 | — | [F₃₅ in all graphs](proofs/f35) | 7, 8 and bipartite samples | — | — |
| 4.1 | 4.1 | [Directed four-cycle with one chord](proofs/oriented) | 6 | 21,480 | 209 |
| 4.2 | 4.2 | [Ordered layers](proofs/layers/stability), [uniqueness](proofs/layers/uniqueness) and [comparison with geometric layers](proofs/layers/geometric) | — | — | — |
| 4.3 | 4.3 | [Directed seven-vertex path without transitive triangles](proofs/path7) | 7 | 16,350 | 163 |
| 4.4 | — | [Directed four-vertex path in all oriented graphs](proofs/path4) | 6 | 21,480 | — |
| 4.5 | — | [Directed five-vertex path in all oriented graphs](proofs/path5) | 6 | 21,480 | — |
| 4.6 | — | [Directed six-vertex path in all oriented graphs](proofs/path6) | 7 | — | — |
| 4.7 | — | Long directed paths via Theorem 3.9 ([P₇](proofs/paths/p7), [P₈](proofs/paths/p8)) and [Li, Liu and Zhang](https://arxiv.org/abs/2612.35147) | — | — | — |
| 4.8 | — | [Inducibility of the seven-vertex Paley tournament](proofs/paley7) | 7 | 456 | 152 |
| 5.1 | 4.4 | [Packing density of 1342, minimal polynomial and stability](proofs/pp1342) | 7 | 5,040 | — |
| 5.2 | — | [Packing density of 2413, uniqueness and weak stability](proofs/pp2413) | 6, 7, 8 | — | — |
| 5.3 | — | Packing 14523 by a direct argument in Section 5.4 | — | — | — |
| 5.4 | — | Packing 23154 and [231654](proofs/pp231654) in Section 5.5 | — | — | — |
| 5.4 | — | [Packing 231564 and 231645](proofs/pp231564-231645) in Section 5.5 | 6, 6 | 720, 720 | 107, 107 |
| 5.5 | — | Packing 215634 via the inversion graph F₃₁, in Section 5.6 | — | — | — |
| 6.1 | 5 | [Four-clique density, stability and the finite classification](proofs/four) | 8 | 6,431 | 835 |
| 6.2, 6.3 | 6 | [Triangle-degrees and the equality cases for joins](proofs/triangles) | 8 | 12,346 | 682 |
| 6.4 | 6 | Unequal joins, by direct counting in Section 6.3 of the report | — | — | — |
| 7.1 | 6 | Tetrahedron coverings via the [triangle-degree inequality](proofs/triangles) in the proof of Theorem 6.2 | 8 | 12,346 | 682 |
| 7.2 | 7 | [Baber–Talbot H₉](proofs/h9) | 7 | 2,851,342 | 25 |
| 7.2 | 7 | [Baber–Talbot H₁₀](proofs/h10) and [stability](proofs/stability) | 6 | 1,503 | 17 |
| 7.3, 7.4 | 8 | [Cancellative triple systems](proofs/fano) | 6 | 804 | 19 |
| 7.5 | — | [Turán density of the pair K₄⁻ and C₅⁽³⁾, stability and equality cases](proofs/k4minus-c5) | 6, 8 | 6,062 colored and 5,704,357 uncolored | — |
| 7.6 | — | [The 714 intervals for the mean squared codegree](proofs/k4minus-c5/prior/spectrum/mixed.tsv) and [verification](proofs/k4minus-c5/prior/spectrum/verify.py) | — | — | — |
| 7.7 | — | [Inducibility of the triple system F₃,₂](proofs/f3-2) | 7 | 7,013,320 | — |
| 7.8 | — | [Bipartite links and independent neighborhoods](proofs/bipartite-links) | 5, 7 | 1,184 colored cases and 456 tournaments | 20 five-vertex cases |
| 8.1 | — | Three, six and seven classes · [R02](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R02.tar.xz), [R08](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R08.tar.xz), [H6](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/H6.tar.xz), [R01](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R01.tar.xz), [Flags](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/Flags.tar.xz) | 7, 8 | — | — |
| 8.2 | — | A relation between star and cycle densities, by the stability theorem for [mixed blowups](proofs/k4minus-c5) | — | — | — |
| 8.3 | — | Stars with a common pair. The formula for all stars is analytic. The extra one-level bound uses [R09](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R09.tar.xz) | 8 | — | — |
| 8.4 | — | The edge and two-star sum, and three-star stability · [Flags](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/Flags.tar.xz), [R03](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R03.tar.xz) | 6, 7 | — | — |
| 8.5 | — | Bipartitions and iterated bipartitions · [R09](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R09.tar.xz), [R06](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R06.tar.xz), [R04](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R04.tar.xz) | — | — | — |
| 8.6 | — | Cliques in links, projective planes and clique blowups · [R03](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R03.tar.xz), [R04](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R04.tar.xz), [R06](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R06.tar.xz), [R08](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R08.tar.xz), [R18](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R18.tar.xz) | — | — | — |
| 8.7 | — | Independent pair neighborhoods and four-cliques in links · [R08](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R08.tar.xz), [Cone](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/Cone.tar.xz) | — | — | — |
| 8.8 | — | Tetrahedra in J₅-free systems, stability and the finite recurrence · [R18](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R18.tar.xz) | 7 | — | — |
| 9.1 | — | [4-uniform tight six-cycle](proofs/4-uniform-tight-cycles/cycle-6) and [cycles of length at least nine](proofs/4-uniform-tight-cycles/cycles-long) with length not divisible by four | 7 | 1,175,070 and 311,537 | 4 and 7 |
| 9.1 | — | [Upper bound of 0.515235 for the tight seven-cycle](proofs/4-uniform-tight-cycles/cycle-7) | 7, 8 | 3,117,369 seven-vertex types | — |
| 9.2 | — | Odd tight cycles minus one edge at [length seven](proofs/4-uniform-tight-cycles/minus-7) and [odd lengths at least nine](proofs/4-uniform-tight-cycles/minus-long) | 7, 8 | 100,349 and 11,839 seven-vertex types | — |
| 9.3 | — | [Five vertices spanning four edges in a K₅⁽⁴⁾-free 4-graph](proofs/k5-four-edges) | 7 | 3,908,438 | 10 |

The programs check the finite calculations. The report describes the structural arguments used with these calculations. The detailed proofs are in the accompanying manuscripts. Some enumerations cover several targets in one pass. The shared data tables retain their original column order.

## Getting the files

Use a sparse checkout to download just this directory. To reproduce the version cited in the paper, copy the full commit hash from the paper's GitHub link and run `git switch --detach HASH` after `cd flag-checks`, replacing `HASH` with that value.

```sh
git clone --filter=blob:none --sparse https://github.com/xliu2022/xliu2022.github.io.git flag-checks
cd flag-checks
git sparse-checkout set flag-algebra-rounding
cd flag-algebra-rounding
```

Check the files before running the programs. Use `sha256sum -c SHA256SUMS` on Linux or `shasum -a 256 -c SHA256SUMS` on macOS. Run the commands from the directory containing this README. Use Python 3.10 or later with assertions enabled. The verification steps use the supplied exact data and require no SDP solver. The programs for Sections 2.1 and 7.2 share a stability check, so keep the directory layout intact.

## Section 2.1. Five vertices spanning five edges

Use NumPy, a C++17 compiler with OpenMP, and the Boost multiprecision headers. Set `CXX` to select the compiler. The check covers all 169 matrix blocks and the full eight-vertex graph catalogue. The separate implementation in `alternate/` uses SageMath.

```sh
python3 proofs/five/verify.py --workers 4 --slacks five-slacks.txt
gzip -dc proofs/five/slacks.txt.gz | cmp - five-slacks.txt
```

## Section 2.2. Seven vertices

Use Linux, SageMath with NumPy, SciPy and NetworkX, and g++ with OpenMP. The first command checks both versions of each of the two certificates, with and without the empty root. The next two cover the eight-edge case. Run each parenthesized command from the directory containing this README.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
(cd proofs/edge75-77 && sage -python verify.py --threads 4 --jobs 1)
(cd proofs/edge78/density && sage -python verify.py --threads 4)
(cd proofs/edge78 && sage -python verify.py --threads 4)
```

## Section 3. Inducibility of graphs

### Section 3.1. Finite blowups

The first two examples use Python 3 with NumPy, g++ with OpenMP and the Boost multiprecision headers. The structure checks read the stored slacks. The commands also compare the recomputed slacks with the copies in the repository.

```sh
for d in p3isolates f76
do
  python3 "proofs/$d/verify.py" --workers 4 --slacks "$d-slacks.txt"
  gzip -dc "proofs/$d/slacks.txt.gz" | cmp - "$d-slacks.txt"
  python3 "proofs/$d/structure.py"
done
```

For Theorem 3.2, run the following four commands with Bash, Python 3.10 or later, NumPy and g++ with C++17 and OpenMP. Install the GMP development headers for the second check of [H and F₁₈](proofs/f18). For [F₃₉](proofs/f39), the two eight-vertex inequalities choose a four-cycle and the seven-vertex certificate controls the remaining component. The [F₅₂ computations](proofs/f52) check the degree and weight arguments. The [F₆₆ calculation](proofs/f66) uses the saved slacks from [the five-vertex example](proofs/p3isolates) above. Run that check first. The partition inequality is strict and each joint inequality has 37 tight graphs. Allow 2 GB of temporary space.

~~~sh
bash proofs/f18/replay.sh 4
bash proofs/f39/replay.sh 4
bash proofs/f52/replay.sh 4
bash proofs/f66/replay.sh 4
~~~

For Theorem 3.3, use Bash, Python 3.10 or later with NumPy and assertions enabled, and g++ with C++17 and OpenMP. The [paw and isolated vertex](proofs/paw-isolate) also require GMP development headers and 64-bit long. Both checks compare two exact enumerations on all 12,346 graphs. For [F₄₈](proofs/f48) the eight-vertex inequality gives the initial partition. Its largest coefficient is strictly negative. The remaining programs check the rooted estimates and the finite comparisons.

~~~sh
bash proofs/paw-isolate/replay.sh 4
bash proofs/f48/replay.sh 4
~~~

The checks for [F₄₀](proofs/f40) in Theorem 3.4 use Python 3, GNU C++17 with OpenMP and 128-bit integers, GMP and gzip. They compare two exact computations on the 12,346 graphs, identify the 257 compatible graphs and verify the estimates used to correct the partition.

~~~sh
OMP_NUM_THREADS=4 bash proofs/f40/replay.sh
~~~

#### A diamond with a pendant path (Theorem 3.5)

The [F₆₃ instructions](proofs/f63) describe the nine positive weights, the certificates and the local estimate. Use NumPy, SciPy, SymPy and a C++17 compiler with OpenMP. Pass `--scalar` to the replay to compare the final Gram contributions with Python integer arithmetic.

~~~sh
python3 -B proofs/f63/defect/exact.py
OMP_NUM_THREADS=4 bash proofs/f63/replay.sh
~~~

### Section 3.2. Quasirandom pairs

The remaining computations for Theorems 3.4 and 3.6 use SageMath with NumPy, SciPy, NetworkX and Arb. Run on Linux with Python assertions enabled. Use a single worker for the verification steps if memory is limited.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
(cd proofs/six && sage -python verify.py --threads 4 --jobs 1)
(cd proofs/f19-23-67 && sage -python verify_exact.py --cases 19 67 23 --threads 4 --jobs 1)
(cd proofs/f19-23-67 && sage -python stability.py)
```

For Theorem 3.7 on [F₃₃](proofs/f33), use Python 3.10 or later with NumPy, GNU g++ with C++17, OpenMP, 128-bit integers and GMP on a system with 64-bit long. The [verification guide](proofs/f33#running-the-checks) explains how to run individual stages. The final stage checks 1,000 parameter intervals and 236,727,205 terminal boxes.

~~~sh
python3 -B proofs/f33/verify.py --threads 4
~~~

### Section 3.3. Recursive constructions

Theorems 3.8 and 3.13 use eight-vertex inequalities to find a partition and local inequalities to correct it. The checks for F₂₂, F₃₄, F₆₂ and F₄₇ cover the initial flag products, the comparisons for a fixed vertex, the cost of changing pairs, and the optimization of the proportions. Use Linux, g++ with OpenMP, SageMath with NumPy and SciPy, and a system Python environment with NumPy and SymPy. The F₄₇ calculation uses all 30,240 orders of the ten proportions up to symmetry. Allow 12 GB of memory and 9 GB of temporary storage for this check.

```sh
(cd proofs/f22 && python3 verify.py --sage "$(command -v sage)" --threads 4)
(cd proofs/f34-62 && python3 verify.py --sage "$(command -v sage)" --threads 4)
(cd proofs/f47 && python3 verify.py --sage "$(command -v sage)" --threads 4)
```

The following independent checks of the eight-vertex inequalities use Python 3, NumPy and g++ with OpenMP.

```sh
(cd proofs/f22 && python3 seed/verify_independent.py --threads 4)
(cd proofs/f34-62 && python3 seed/verify_second.py --threads 4)
(cd proofs/f47 && python3 seed/second.py --threads 4 certificates/seed47)
```

For F₇₄ the [rook graph verifier](proofs/f74/verify.py) needs Python 3.10 or later, NumPy and a C++17 compiler with OpenMP and signed 128-bit integers. The compiler defaults to `g++`. Set `CXX` if necessary. Allow 2 GB of temporary storage. The following command runs both parts.

```sh
python3 proofs/f74/verify.py --threads 4
```

Use `--part seed` for the eight-vertex calculation. Two enumerations compare the flag products on all 12,346 graphs. The [170 integer Gram factors](proofs/f74/certificates/seed74/factors.npz) give an expected partition error below 1/20,000, including the squared deviations of the nine class proportions. Use `--part local` to rebuild the neighborhood and pair counts, check the [subdivision certificate](proofs/f74/certificates/root74-tree.txt) on all 9! coordinate orders, and verify the repair and proportion inequalities.

For F₂₆ and F₂₉ use Python 3.10 or later with NumPy and assertions enabled, and a Linux C++17 compiler named `g++` with OpenMP, signed 128-bit integers and signed overflow checks. The verification programs work offline. They do not require SageMath or an SDP solver.

For F₂₆, the [partition certificate](proofs/f26/source/previous/seed26) and [second certificate](proofs/f26/forbidden/structure) control the initial Petersen partition and a weighted sum of the densities of the path on six vertices, the bull and the house. The following checks include both flag enumerations, local counts, class sizes and the final inequalities. The last command also checks that the two sets of [coverage records](proofs/f26/vertex/status.json) account for the same 272,160 cases. It does not repeat the subdivisions.

```sh
(cd proofs/f26 && python3 verify.py --only previous --threads 4)
(cd proofs/f26 && python3 forbidden/verify.py --threads 4)
(cd proofs/f26 && python3 verify.py --only local --threads 4)
(cd proofs/f26 && python3 vertex/verify.py --only finite)
```

To rerun the full F₂₆ proof, including the eight intervals used for the repair estimate and all 30,240 coordinate orders up to symmetry in each of the nine intervals used for the vertex estimates, run the following command. Allow at least 35 GB of temporary storage, about 13 GiB of memory per concurrent interval and substantial CPU time. Set `TMPDIR` to a larger volume if necessary. The option `--parallel 1` runs one interval at a time.

```sh
(cd proofs/f26 && python3 vertex/verify.py --prior --threads 4 --parallel 1)
```

### Section 3.4. Induced paths (Theorems 3.9–3.11 and Proposition 3.12)

The [verification guide](proofs/paths) lists the dependencies, counts and normalization for each path. Run each target independently with Python 3.10 or later, NumPy and assertions enabled. P₄ also needs Numba. P₆, P₇ and P₈ use Bash and GNU compilers with C++17, OpenMP and 128-bit integers.

~~~sh
OMP_NUM_THREADS=4 bash proofs/paths/p7/replay.sh
OMP_NUM_THREADS=4 bash proofs/paths/p8/replay.sh
bash proofs/paths/p6/replay.sh 4
python3 -B -u proofs/paths/p5/verify.py
python3 -B -u proofs/paths/p4/verify.py
~~~

For the weight inequality in Theorem 3.11, run `python3 -IB proofs/f44/global/weights/check_weights.py`. The [weight certificate](proofs/f44/global/weights) is also used for the house and an isolated vertex in Theorem 3.14. The argument passing from finite samples to the extremal graphon is in Section 3.4.

### Section 3.5. An isolated vertex and a recursive component

For F₂₉ the [verifier](proofs/f29/verify_all.py) compares two enumerations of the eight-vertex inequalities on all 12,346 graphs. It checks the [partition bound](proofs/f29/certificates/plainseed) of 0.00049, the [local estimates](proofs/f29/certificates/local.json) up to 0.00055 in twelve intervals and the algebraic maximum for two disjoint iterated pentagon blowups. Allow 2 GB of temporary storage. The integer factors for the preliminary bound were obtained from the [six-vertex project](https://github.com/bodnalev/WarwickProjects/blob/29d205e2ea1e00da92fcf3184489d509ba0e93cd/levente/ind_6vtx/final/certs/inexact_29.pickle). Verification uses only the included integer factors.

```sh
python3 proofs/f29/verify_all.py --threads 4
```

#### The house and an isolated vertex (Theorem 3.14)

The [F₄₄ instructions](proofs/f44) give the exact value, the scope of the checks and a standalone NumPy test of the seven-vertex certificate. The full check also uses the existing P₅ directory, SciPy and a C++17 compiler with OpenMP.

~~~sh
python3 -B proofs/f44/pentagon/seven/verify.py
OMP_NUM_THREADS=4 bash proofs/f44/replay.sh
~~~

### Section 3.6. Large recursive constructions

For Theorem 3.15 on [F₄₅](proofs/f45), use Python 3.10 or later with NumPy and SciPy, nauty's geng on PATH, and C11 and C++17 compilers with OpenMP. The [verification guide](proofs/f45/README.md) lists the dependencies and the four stages. The ten-vertex calculation covers all 12,005,168 graphs up to isomorphism. The other checks recover the 27 classes and their proportions. The two vendor directories include [Lluis Eriksson's certificates](https://github.com/lluiseriksson/schlafli-f45-exact-inducibility/tree/5d395ba17181f5e01f7d9d8782b0b5704065f68e) with their MIT license.

~~~sh
python3 proofs/f45/verify.py --threads 4
~~~

#### The line graph of K₈ (Theorem 3.16)

The [F₄₆ instructions](proofs/f46) cover the seven-cycle partition, the class masses and the local estimates for correcting errors. Use Python 3.10 or later with NumPy and GNU `g++` with C++17 and OpenMP. Allow about 2 GiB of temporary space.

~~~sh
OMP_NUM_THREADS=6 ALT_THREADS=4 python3 -B -u proofs/f46/replay.py
~~~

### Section 3.7. The split cube (Theorem 3.17)

The [F₃₅ verification](proofs/f35) uses Bash, gzip, GNU g++ with OpenMP and signed 128-bit integers, and Python 3.10 or later with NumPy, SciPy and SymPy. Set `CXX` and `PY` to select the compiler and interpreter. No optimization software is needed.

~~~sh
bash proofs/f35/replay.sh
~~~

1. The seven-vertex inequalities in [general](proofs/f35/general) exclude triangles in the support of a maximizing weighted graph. They compare experiments rooted at one vertex and at an edge or a triangle.
2. The [triangle-free checks](proofs/f35/bip/cross/triangle) use 2,022 rooted and 410 unrooted eight-vertex graphs. They exclude low degree and a five-cycle. The degree bound then rules out longer shortest odd cycles.
3. The [rectangular samples](proofs/f35/bip/seed) give four groups on each side. The [missing-edge estimates](proofs/f35/bip/cross) and [polynomial inequalities](proofs/f35/bip/kernel) optimize over the remaining errors and the four diagonal blocks.

The maximizing construction splits each of the two distinguished classes into seven equal parts. Each distinguished class occupies the fraction s of its side, where s is the unique root of 8635s³ − 20760s² + 15372s − 2842 in (0.27, 0.28). The weight in the full graph is s/2.

## Section 4.1. Inducibility of an oriented four-cycle with a chord

Use NumPy and a C++17 compiler with OpenMP for the density check. Set `CXX` if necessary. The stability check uses the Python standard library. Both read the same four-block certificate.

```sh
python3 proofs/oriented/verify.py --workers 4
python3 proofs/oriented/check_or27.py proofs/oriented/certificate.json.gz
```

The second command checks eight degree identities and all 84 flags rooted at an arc that fail local transitivity. The [oriented graph directory](proofs/oriented) also contains an independent enumeration and the scripts for reconstructing the certificate.

## Section 4.2. Ordered layers

Use Bash and `sha256sum` for the two verification scripts. For the general stability checks, use Linux with a C++17 compiler and nauty's `geng` and `directg`. Set `NAUTY_BIN` to their directory if necessary. The layer optimization and geometric comparison use only the Python standard library. The uniqueness program checks the density enclosure of width 10⁻³².

```sh
OR22_WORKERS=4 bash proofs/layers/stability/verify.sh
bash proofs/layers/uniqueness/verify.sh
(cd proofs/layers/geometric && python3 layers.py lower22.json)
```

## Section 4.3. The directed path

The path certificate uses SageMath, a C++17 compiler with OpenMP, and nauty. The script looks in the Sage installation for the nauty include directory and static library. Set `NAUTY_INCLUDE`, `NAUTY_LIB`, `CXX` and `SAGE_BIN` to override these paths. The first command includes the extension test. The second runs this test separately with Python 3.

```sh
OR14_THREADS=4 bash proofs/path7/verify.sh
python3 proofs/path7/path_extensions.py
```

## Section 4.4. The unrestricted directed four-vertex path

Theorem 4.4 gives inducibility 6/31 for the induced path 1 → 2 → 3 → 4 in oriented graphs. The other three pairs have no arc. Transitive triangles are allowed in the host. The unique extremal limit is the iterated balanced blowup of the directed five-cycle. The edit stability exponent is 1/3.

Run the five checks from the directory containing this README.

```sh
bash proofs/path4/replay.sh
```

Use Bash, Python 3 with assertions enabled and a C++17 compiler supporting signed 128-bit integers. The script uses the Boost.Multiprecision headers when available or GMP with its C++ interface. Set `CXX` and `PYTHON` to select the executables. To use a particular GMP installation set `GMP_PREFIX` to its prefix.

1. [seed.cpp](proofs/path4/check/seed.cpp) reads [full2-gram.txt](proofs/path4/data/full2-gram.txt) and verifies a preliminary density bound on all 21,480 six-vertex oriented graphs up to isomorphism.
2. The same program reads [a3-local.txt](proofs/path4/data/a3-local.txt) and bounds the cost of an initial partition around an induced path. Each certificate has 45 Gram blocks. The two auxiliary scores attain their maxima on two and one configurations, respectively.
3. [far.cpp](proofs/path4/check/far.cpp) reconstructs the subdivision in [far.tree](proofs/path4/data/far.tree) and checks 4,906,656 corners to place each vertex in one of the five classes.
4. [near.py](proofs/path4/check/near.py) verifies 99,000 coefficients bounding the gain from changing a vertex's relations to the other classes.
5. [logic.py](proofs/path4/check/logic.py) checks the path patterns, the effects of errors on pairs, the certificate headers and the rational inequalities. The smallest final margin is 71333/200000000.

The expected last line is `PASS. All five exact checks completed.` The argument in Section 4.4 uses these inequalities to eliminate incorrect pairs between classes and then iterates the partition.

## Section 4.5. The unrestricted directed five-vertex path

Theorem 4.5 gives inducibility 24/259 for the induced path 1 → 2 → 3 → 4 → 5. All other pairs in the sample are nonadjacent. The unique extremal limit is the iterated balanced blowup of the directed six-cycle. Near-extremal oriented graphs can be brought to this construction by changing the states of o(n²) pairs.

From the directory containing this README, run

```sh
bash proofs/path5/replay.sh
```

Use Python 3.10 or later with assertions enabled and a C++17 compiler with 64-bit long and signed 128-bit integers. The program uses Boost.Multiprecision headers if available. Alternatively, install GMP with its C++ interface and set GMP_PREFIX to the installation prefix. CXX and PYTHON select the compiler and interpreter. No Python packages or optimization software are needed.

1. [marker.cpp](proofs/path5/check/marker.cpp) reconstructs the 45 integer Gram factors from [direct.txt](proofs/path5/data/direct.txt) and evaluates the partition inequality on all 21,480 six-vertex oriented graphs up to isomorphism. The auxiliary score has one maximizing class. The strict bound on this score locates an induced four-vertex path from which the six classes can be recovered.
2. [star.cpp](proofs/path5/check/star.cpp) checks 2,299,200 coefficient indices up to cyclic shifts for the comparison at one vertex. It also enumerates all 729 patterns of relations to the six classes.
3. [adjacent.py](proofs/path5/check/adjacent.py) verifies 20,250 inequalities for a pair in different classes and 440 cases involving a third vertex.
4. [calculus.py](proofs/path5/check/calculus.py) checks the initial estimates and bounds the final expression on 205 intervals by rational arithmetic. The last comparison has a margin greater than 0.0014.

The expected last line is `PASS. All four exact checks completed.` The argument in the report uses these inequalities to rule out incorrect pairs between classes. The upper bound on the auxiliary score alone does not give the inducibility.

## Section 4.6. The unrestricted directed six-vertex path

Use Bash, gzip, GNU g++ with OpenMP and signed 128-bit integers, and Python 3.10 or later. The variables `CXX` and `PY` select the compiler and interpreter.

~~~sh
bash proofs/path6/replay.sh
~~~

The [seven-vertex check](proofs/path6/check.cpp) evaluates 635 Gram blocks. The 1,185,870 extensions include ties in the choice of a deleted vertex. The score bounds the error in a partition obtained from an induced directed five-vertex path. The remaining [checks](proofs/path6) bound extensions through one vertex, pairs of errors sharing a vertex and the final inequalities in the Bernstein basis. Together with the counting argument in Theorem 4.6 these give the density 120/2801.

## Section 4.7. Long directed paths

Section 4.7 applies the undirected path results to directed paths. Its two small unrestricted cases use the [seven-vertex](proofs/paths/p7) and [eight-vertex](proofs/paths/p8) path certificates from Theorem 3.9. The large-order arguments use [Li, Liu and Zhang](https://arxiv.org/abs/2612.35147) and require no additional computations.

## Section 4.8. The Paley tournament on seven vertices

The [Paley verifier](proofs/paley7/verify.py) uses the Python standard library. It checks the 15 blocks of the rational certificate for 5/817 and all 2,097,152 labeled tournaments on seven vertices. Exactly 152 of the 456 isomorphism classes are tight. Of the 128 ways to add a vertex to a marked Paley tournament, the replacement test leaves 14 ways to copy a mark and two ways to orient all seven new arcs alike.

~~~sh
python3 -B proofs/paley7/verify.py
~~~

## Section 5.2. Packing 1342

For [the permutation 1342](proofs/pp1342), use Bash, Python 3.10 or later, NumPy, python-flint and GNU g++ with C++17 and OpenMP. The checks cover seven-point flag inequalities, the geometric decomposition, interval bounds, the seven-block optimum and the [degree-144 polynomial](proofs/pp1342/results/p1342.json). The argument sets the number of workers.

~~~sh
bash proofs/pp1342/replay.sh 4
~~~

Root isolation and the irreducibility check modulo 31 can be run separately with `python3 -IB proofs/pp1342/isolate.py`. The full replay also verifies the elimination of the weights.

## Section 5.3. Packing 2413 (Theorem 5.2)

The [verification guide](proofs/pp2413) describes the five stages. Run them together with

```bash
OMP_NUM_THREADS=4 bash proofs/pp2413/replay.sh
```

## Section 5.5. Four patterns beginning with 231 (Theorem 5.4)

Put η = 2√3 − 3. The optimal first block is the unique 231 maximizer U. Its mass is 3/5 for 23154 and 1/2 in the three six-point problems. The table gives the second block and the exact packing density. For each target, near-maximizers disagree with the corresponding rounded permutations on o(n²) pairs of positions.

| Pattern | Second block | Density |
| --- | --- | ---: |
| 23154 | Decreasing segment | 216η/625 |
| 231654 | Decreasing segment | 5η/16 |
| 231564 | U | 5η²/16 |
| 231645 | U reflected in the main diagonal | 5η²/16 |

### Decreasing final block

The argument for 23154 uses no certificate. The two checks for 231654 need Python 3.9 or later and the standard library.

```sh
python3 -I proofs/pp231654/check.py
python3 -I proofs/pp231654/independent.py
```

[check.py](proofs/pp231654/check.py) verifies the [coefficient table](proofs/pp231654/certificate.json) by exact arithmetic in ℚ(√3). This includes the three-point identity, the possible adjacent pairs and the positive Bernstein coefficients on the two halves of the unit interval. [independent.py](proofs/pp231654/independent.py) checks 1,200 ways of doubling an entry of a five-point pattern, the roles of the topmost and rightmost points, and the polynomial identities without reading the table. Both programs should print PASS.

### Two three-point blocks

Use Python 3.10 or later with the standard library. From the directory containing this README, run

```sh
python3 -I proofs/pp231564-231645/roles.py
python3 -I proofs/pp231564-231645/verify.py
```

[roles.py](proofs/pp231564-231645/roles.py) verifies the three-point square identity, the recursion for U, the direct sum cuts and the exact constant. [verify.py](proofs/pp231564-231645/verify.py) reads separate certificates for [231564](proofs/pp231564-231645/cert/231564.json.gz) and [231645](proofs/pp231564-231645/cert/231645.json.gz). Each contains 27 pairs of matrices K and Y over ℚ(√3), with Gram matrix K Y Kᵀ. A row entry [j,a,b] with matrix denominator d represents (a+b√3)/d in column j. The verifier checks Y > I/250 by integer elimination and reconstructs all flag products with 0, 2 or 4 roots.

For each target the expected result is 100,800 ordered products, 107 tight rows and 613 slacks strictly larger than 3/100. The 107 permutations are exactly the direct sums of two blocks each avoiding 132 and 213, with empty blocks allowed. The passage from six-point samples to a global decomposition and the uniqueness and stability arguments are analytic.

## Section 6.1. Four-cliques

Use SageMath with NumPy, a C++17 compiler, and the nauty programs `geng` and `labelg`. The verifier works over the real cubic field generated by the cube root of 2. It includes the structural checks. The optional `--recount` step checks every labelling of each graph.

```sh
sage -python proofs/four/certificate/verify.py --recount
```

The [format description](proofs/four/certificate/FORMAT.txt) explains the complement convention. For a positive integer n, `python3 proofs/four/part_sizes.py n` lists all minimizing vectors in the candidate range. The classification theorem applies to sufficiently large n and provides no explicit starting order.

## Section 6.2. Triangle-degrees

Use NumPy. Set `--jobs 1` on systems without fork. The certificate check includes the two ranks used for stability. The last two programs check the family of counterexamples and the integer bounds and examples at order 54.

```sh
python3 proofs/triangles/certificate/verify.py --jobs 2
python3 proofs/triangles/construction/verify.py
python3 proofs/triangles/construction/verify_54.py
```

## Section 7.2. Two forbidden triple systems

The H₁₀ check uses the Python standard library. The H₉ check also needs a C++17 compiler with OpenMP and signed 128-bit integers. Set `CXX` if necessary.

```sh
python3 proofs/h10/verify.py --slacks h10-slacks.txt
gzip -dc proofs/h10/slacks.txt.gz | cmp - h10-slacks.txt
python3 proofs/h9/verify.py --workers 4
```

For H₉ the main proof combines six- and seven-vertex terms. The separate six-vertex computation alone gives a slightly weaker upper bound. The following optional commands verify that intermediate bound, a second seven-vertex certificate, all 28,253,104 admissible extensions before deduplication, and a second H₁₀ certificate.

```sh
python3 proofs/h9/verify_six.py
python3 proofs/h9/verify.py --workers 4 --certificate proofs/h9/certificate-2.json.gz
python3 proofs/h9/verify.py --workers 4 --all-anchors
python3 proofs/h10/verify.py --certificate proofs/h10/certificate-regenerated.json.gz
```

### Stability in Sections 2.1 and 7.2

Run the density checks above first. This NumPy program reads the same certificate data directly from `proofs/five` and `proofs/h10`. It checks the 936 degree identities, the 465 tight graphs and their 119,040 extensions, the five-vertex counts, and the strict slack for each of the 557 H₁₀ hosts containing a tetrahedron.

```sh
python3 proofs/stability/verify.py --workers 4
```

An optional independent check of the nine-vertex assertion uses the `five-slacks.txt` produced in Section 2.1 and a graph6 stream from nauty. It should report 274,668 classes, 940 allowed classes, and zero counterexamples.

```sh
c++ -std=c++17 -O3 proofs/stability/audit9.cpp -o audit9
geng -q 9 | ./audit9 five-slacks.txt
```

## Section 7.3. Cancellative triple systems

The following command needs only Python's standard library. It checks all 804 joint configurations of pairs and triples and identifies the 19 tight ones.

```sh
python3 proofs/fano/supplementary/verify.py proofs/fano/supplementary/certificate.json.gz
```

The [Fano directory](proofs/fano) includes the [exact certificate](proofs/fano/supplementary/certificate.json.gz), [verification script](proofs/fano/supplementary/verify.py), and [instructions and input files for repeating the search and rounding](proofs/fano/reproduction).

## Forbidding a tetrahedron minus one edge and a tight five-cycle (Theorem 7.5 and Corollary 7.6)

The [verification guide](proofs/k4minus-c5) lists the requirements and the individual checks. The full run includes the exact reconstruction of all 714 intervals.

```bash
python3 -B proofs/k4minus-c5/verify.py --jobs 8
```

## Section 7.5. Inducibility of F₃,₂ (Theorem 7.7)

Use Bash, GNU g++ with OpenMP and signed 128-bit integers, and Python 3.10 or later. The variables `CXX` and `PY` select the compiler and interpreter.

~~~sh
bash proofs/f3-2/replay.sh
~~~

The [local check](proofs/f3-2/localcheck.py) verifies the inequalities for reassignment and the possible errors on five vertices. The [partition check](proofs/f3-2/verify.cpp) evaluates [44 integer Gram factors](proofs/f3-2/factors.txt) on all 7,013,320 isomorphism classes of seven-vertex triple systems. Its 10,981,433 visits include ties. The bound 349324/1000000 concerns an auxiliary score with a penalty for a poor partition. After correcting the triples meeting the second class, the induced density is bounded by the maximum of 10x²(1−x)³/(1−x⁵) over 0 < x < 1.

## Section 7.6. Bipartite links and independent neighborhoods (Theorem 7.8)

The [five-vertex check](proofs/bipartite-links/check5.py) proves the upper bound 1/4. It checks six matrices and 1,184 cases obtained by choosing a link coloring and a subset of its compatible triples. It also checks the local properties of the 20 tight cases. The [seven-vertex check](proofs/bipartite-links/balance.py) verifies the balance identity used in the stability argument on all 456 tournaments up to isomorphism. Both use the Python standard library.

~~~sh
python3 -B proofs/bipartite-links/check5.py
python3 -B proofs/bipartite-links/balance.py
~~~

## Checking the generalized densities

Section 8 of the report uses the [shared directory](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2) for generalized Turán problems. Its [index](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/index.csv) gives the forbidden family, target and scope of every calculation. The middle columns below match the rows of Table 1 in the report to the corresponding entries of the [survey by Chen, Deng, Hou, Hu, Liu, Luo, Zhang and Zhao](../Unpolished_Manuscripts/A%20mini-survey%20on%20generalized%20Turan%20problems%20for%20hypergraphs.pdf), in the same order. The starred row (05.03) is a known case included for comparison.

| Result | Table 1 rows | Survey entries in row order | Verification |
| --- | --- | --- | --- |
| 8.1 | 1–8 | 02.02, 02.08, 12.08, 02.09, 12.09, 07.03, 07.08, 14.08 | H6 for six points, R02 and R08 for iterated blowups on three and seven points, R01 for the one-level cycle counts and Flags (`C53K43mF32_S3.json.xz`) for 14.03. The earlier edge result 07.01 is [Theorem 7.5](proofs/k4minus-c5). |
| 8.2 | — | — | The identity follows by iterating either first split in Theorem 7.5. |
| 8.3 | 9–10 | 05.04, 13.04 | The sampling argument applies to all stars. R09 checks the one-level bound with independent pair neighborhoods. |
| 8.4 | 16 | 03.03 | R03 checks cyclic partitions. The joint certificate in Flags is `K43_edge+S2.json.xz`. |
| 8.5 | 17–21 | 04.08, 04.09, 06.03, 06.04, 06.10 | R09 checks the two cycle counts, R06 the star counts and R04 the suspension. |
| 8.6 | 11–13, 23–35 | 06.06, 10.06, 11.07, 10.02, 11.02, 10.03, 11.03, 10.04, 11.04, 11.10, 10.05, 11.05, 10.08, 11.08, 10.09, 11.09 | R03, R04 and R06 check the plane constructions. The bounds for a tetrahedron minus an edge follow by counting triangles in links. R08 checks the complete blowups. For 11.06 see Theorem 8.8. |
| 8.7 | 14–15, 22 | 15.04, 16.04, 16.10 | R08 checks stars. Cone checks the estimates for the finite problem with independently chosen partitions at the centers. |
| 8.8 | 36 | 11.06 | [R18](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/checks/R18.tar.xz) checks the seven-vertex inequality, the affine plane calculations and the estimates for stability and integer rounding. |

From this directory, extend the sparse checkout above and run the checks for Theorem 8.8 as follows.

```sh
cd ..
git sparse-checkout add FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2
cd FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2
python3 -IB verify.py R18
```

The [instructions](../FlagAlgebra_Certificate/HypergraphGeneralizeTuran/v2/README.md) give the compiler requirements and the commands for other groups. R18 supersedes the earlier upper bound for 11.06 in R15. The finite checks supply inequalities used in the proofs. The stability and exact results also require the structural arguments in the manuscripts.

## 4-uniform tight cycles (Theorems 9.1 and 9.2)

The [tight cycle directory](proofs/4-uniform-tight-cycles) contains the five sets of certificates and their verification programs. The [instructions](proofs/4-uniform-tight-cycles#running-the-checks) list the compiler and Python requirements and explain how to run one calculation at a time. From the directory containing this README, run all five with

```bash
bash proofs/4-uniform-tight-cycles/check.sh
```

## Section 9.3. Five vertices spanning four edges

The [seven-vertex certificate](proofs/k5-four-edges/all.cert) bounds the proportion of five-sets spanning four edges in a K₅⁽⁴⁾-free 4-graph by 25/32 in the limit. The checker uses Bash, Python 3.10 or later and GNU g++ with C++17 and OpenMP. Set `CXX` to the GNU compiler if it has a versioned name. Set `OMP_NUM_THREADS` to change the default of six threads.

~~~sh
bash proofs/k5-four-edges/verify.sh --both
~~~

The Python check verifies positive semidefiniteness, the one-root coefficient and the construction with signs on cross pairs. The first integer enumeration extends six-vertex graphs by a vertex of minimum degree. It checks 19,417,289 extensions, including ties. With `--both`, a separate enumeration checks all 5,040 orderings of each of the 3,908,438 isomorphism classes. Of these classes, 423 have an even number of edges on every five-set and ten give equality. Both checks give the same minimum positive slack. Omit `--both` to run the first enumeration alone.

The upper bound follows from this certificate. The conclusions about the limiting distribution and edit distance also use [Mackey, Theorems 1.2 and 1.3](https://arxiv.org/abs/2611.32833v2).
