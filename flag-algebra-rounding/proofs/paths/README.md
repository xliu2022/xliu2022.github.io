# Inducibility of the undirected paths P₇ and P₈

Theorem 3.10 of *Flag Algebras, Codex, and an Expensive Workstation* concerns induced paths in unrestricted simple graphs. The [directed path](../path7) is a separate problem.

| Target | Inducibility | Unique extremal graphon | Flag orders |
| --- | --- | --- | --- |
| [P₇](p7) | 7!/(8⁶ − 1) = 80/4161 | Iterated balanced blowup of C₈ | 8 and 10 |
| [P₈](p8) | 8!/(9⁷ − 1) = 5040/597871 | Iterated balanced blowup of C₉ | 8 and 9 |

The stability statement allows o(n²) edge edits. The programs verify the finite computations in the proofs. The passages from finite counts to graphon inequalities and from uniqueness to edit stability are analytical.

## Running the checks

Each directory is self-contained. Use Bash, Python 3.10 or later with NumPy and assertions enabled, and GNU gcc and g++ with C++17, OpenMP, 128-bit integers and undefined-behavior checks. Allow at least 4 GB of free temporary space. The checks run offline. The optional Python module gmpy2 accelerates the second rational interval check for P₇.

From this directory, run either or both commands. Adjust the thread count to suit the machine.

```sh
(cd p7 && sha256sum -c SHA256SUMS && OMP_NUM_THREADS=4 bash replay.sh)
(cd p8 && sha256sum -c SHA256SUMS && OMP_NUM_THREADS=4 bash replay.sh)
```

On macOS use `shasum -a 256` in place of `sha256sum`. The names `gcc` and `g++` should select GNU compilers. On systems without the GNU sanitizer runtime, GNU compilers can use `-fsanitize-undefined-trap-on-error` to trap on the checks. The ten-vertex verifier in [check10.cpp](p7/flags/check10.cpp) uses BMI2 bit extraction when available and a portable bit-by-bit implementation otherwise. Both implementations read the same integer certificates.

A successful run ends with `PASS P7 finite checks` or `PASS all checks in P8-joint`.

## What the programs check

Let r and c denote the induced densities of the path and the cycle, respectively. The ratio bounds below assume r is at least the density in the iterated construction.

- The [P₇ verifier](p7/flags) checks three integer certificates for the path density, the bound r/c < 8.173 and the cost of the first partition. Each check covers 23,650,063 extensions of nine-vertex graphs, with a maximum-degree vertex added last. These extensions can repeat isomorphism classes.
- The [P₈ verifier](p8/flags) checks two sets of integer vectors, each giving r/c < 9.18. The checks cover all 12,346 eight-vertex and 274,668 nine-vertex graphs up to isomorphism. The nine-vertex verifier adapts the earlier Audit_C7_C10 code.
- The local checks for [P₇](p7/local) and [P₈](p8/local) count paths gained and lost under corrections and verify the inequalities used near a balanced cyclic partition.
- The cycle checks for [P₇](p7/check) and [P₈](p8/check) reconstruct the joint tables, verify the multiplicities of matchings of incorrect pairs and check the final interval bounds in two ways. Both counts use the same adjacencies to one representative from each class. If the local criterion were to fail, the upper bounds for $k^k c/k!$ would be strictly below 8000/8173 for k = 8 and 50/51 for k = 9, contradicting the flag bounds.
