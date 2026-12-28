# Inducibility of paths on four through eight vertices

Section 3.5 of *Flag Algebras, Codex, and an Expensive Workstation* concerns induced paths in unrestricted simple graphs. The [directed path](../path7) in Section 4 is a separate problem. Here Pₜ has t vertices. The count $N_t(G)$ is the number of unordered t-sets inducing Pₜ.

| Result | Target | Density or bound | Construction |
| --- | --- | --- | --- |
| Theorem 3.10 | [P₇](p7) | 7!/(8⁶ − 1) = 80/4161 | Iterated balanced blowup of C₈ |
| Theorem 3.10 | [P₈](p8) | 8!/(9⁷ − 1) = 5040/597871 | Iterated balanced blowup of C₉ |
| Theorem 3.11 | [P₆ = F₃₀](p6) | 480/11111 | Iterated balanced blowup of the pentagonal prism |
| Theorem 3.12 | [P₅](p5) | 720/7619 | Iterated balanced blowup of J(6,3) |
| Proposition 3.13 | [P₄](p4) | 6600/32767 ≤ I(P₄) < 0.203323591543 | The known 32-vertex construction gives the lower bound. The exact value is open. |

The programs verify the finite computations in the proofs. The deductions from these inequalities, including recursion and stability, use mathematical arguments. The files here suffice to reproduce the calculations offline without a solver or external graph database.

## Running the checks

Each target directory is self-contained. Start in this directory. Use a 64-bit installation of Python 3.10 or later with NumPy and assertions enabled. For P₄ also install Numba and allow several GB of memory. The [P₄ requirements](p4/requirements.txt) and [P₅ requirements](p5/requirements.txt) record the package versions used in the original checks.

For P₆ through P₈ use Bash and GNU g++ with C++17, OpenMP, 128-bit integers and undefined-behavior checks. P₇ and P₈ also use GNU gcc. Allow at least 4 GB of temporary storage and adjust the worker counts as needed. The optional Python module gmpy2 accelerates the second rational interval check for P₇.

```sh
(cd p4 && sha256sum -c SHA256SUMS && python3 -B -u verify.py)
(cd p5 && sha256sum -c SHA256SUMS && python3 -B -u verify.py)
(cd p6 && sha256sum -c SHA256SUMS && bash replay.sh 4)
(cd p7 && sha256sum -c SHA256SUMS && OMP_NUM_THREADS=4 bash replay.sh)
(cd p8 && sha256sum -c SHA256SUMS && OMP_NUM_THREADS=4 bash replay.sh)
```

On macOS use `shasum -a 256` in place of `sha256sum`. The names `gcc` and `g++` should select GNU compilers. On systems without the GNU sanitizer runtime, GNU compilers can use `-fsanitize-undefined-trap-on-error` to trap on the checks. The ten-vertex verifier in [check10.cpp](p7/flags/check10.cpp) uses BMI2 bit extraction when available and a portable bit-by-bit implementation otherwise. Both implementations read the same integer certificates.

Each full run should exit successfully and end with a line beginning `PASS`. For P₆, append `--part seed`, `--part local` or `--part finite` to run an individual stage.

## What the programs check

**P₄.** The [verifier](p4/verify.py) checks the known lower bound from 8,800 paths on 32 vertices. For the upper bound it tests the nine-vertex matrices, evaluates ten-vertex scores on 6,002,584 classes up to isomorphism and complementation, and bounds averages over eleven and twelve vertices by extending only high-scoring graphs. It verifies the rational upper bound

```text
7312385348888562950052362655327967 / 35964273960662413028936908800000000
```

The search used starting data from [Lidický and Volec](https://arxiv.org/abs/2610.33850). The verifier uses the supplied integer files.

**P₅.** The [eight-vertex checks](p5/anchor) find a pentagon distinguishing twenty classes. The [local checks](p5/local) examine all 2²⁰ binary neighborhoods and verify the inequalities for changing individual vertices and pairs. The [polynomial certificate](p5/weighted) checks 34 matrix restrictions and all 177,100 degree-six monomials. The files label the triples by 0 through 5. Add one to each element for the numbering in the report. The finite substitution theorem applies to n ≥ 10¹⁴ and gives class sizes n/20 + O(1).

**P₆.** The [eight-vertex checks](p6/seed) verify 28 certificates on 12,346 graphs each, including a second evaluation of all 345,688 scores. The [local programs](p6/core) and [cross-checks](p6/check) rebuild the path counts and verify the recursive deficit inequality. The [finite check](p6/core/finite.py) examines 25,373 integer deviation vectors for the ten residues of n modulo 10. The finite classification applies to n ≥ 10¹⁰. In the stability argument the finite deficit is $480/11111-720N_6(G)/n^6$.

**P₇ and P₈.** Let r and c denote the induced densities of the path and the cycle, respectively. The ratio bounds below assume r is at least the density in the iterated construction.

- The [P₇ verifier](p7/flags) checks three integer certificates for the path density, the bound r/c < 8.173 and the cost of the first partition. Each check covers 23,650,063 extensions of nine-vertex graphs, with a maximum-degree vertex added last. These extensions can repeat isomorphism classes.
- The [P₈ verifier](p8/flags) checks two sets of integer vectors, each giving r/c < 9.18. The checks cover all 12,346 eight-vertex and 274,668 nine-vertex graphs up to isomorphism. The nine-vertex verifier adapts the earlier Audit_C7_C10 code.
- The local checks for [P₇](p7/local) and [P₈](p8/local) count paths gained and lost under corrections and verify the inequalities used near a balanced cyclic partition.
- The cycle checks for [P₇](p7/check) and [P₈](p8/check) reconstruct the joint tables, verify the multiplicities of matchings of incorrect pairs and check the final interval bounds in two ways. The joint counts use the same adjacencies to one representative from each class. If the local criterion were to fail, the upper bounds for $k^k c/k!$ would be strictly below 8000/8173 for k = 8 and 50/51 for k = 9, contradicting the flag bounds.
