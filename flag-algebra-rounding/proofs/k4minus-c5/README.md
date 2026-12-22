# Forbidding a tetrahedron minus one edge and a tight five-cycle

Theorem 7.5 and Corollary 7.6 of *Flag Algebras, Codex, and an Expensive Workstation* concern triple systems avoiding both $K_4^-$ and $C_5^{(3)}$. The Turán density is $1/4$. At each step the extremal construction can use a single triple or two edge-disjoint Fano planes on the same seven vertices.

## Running the checks

Use Python 3.10 or later with assertions enabled and GNU gcc and g++ with C11, C++17, OpenMP, 128-bit integers and the undefined behavior sanitizer. Python uses only its standard library. Allow about 8 GB of temporary disk space and several GB of memory. Run these commands from this directory.

```bash
sha256sum -c SHA256SUMS
python3 -B verify.py --jobs 8
```

On macOS the checksum command is `shasum -a 256 -c SHA256SUMS`. The full run ends with `PASS all` and the elapsed time. All large host lists and intermediate tables are regenerated in temporary directories. No SDP solver or network access is needed.

## What is verified

- `python3 -B verify.py --only local` checks the numerical thresholds, the templates, all 24 pair closures and the three-color contradiction for $0.205\le T_3\le 0.219$. [exact.cpp](exact.cpp) and [audit.cpp](audit.cpp) evaluate [six.cert](six.cert) independently. The two signed integer numerators must agree and be negative in every one of the 6,062 colored isomorphism classes.
- `python3 -B verify.py --only prior --jobs 8` repeats the preceding checks. [old](prior/old) includes the coarse bound $0.25063$, the seven-part argument and the first three-part inequalities. [three](prior/three) tightens the three-part threshold to $0.219$. [global](prior/global) checks the four eight-vertex inequalities `low`, `reach`, `joint187` and `high` on 5,704,357 admissible classes by two methods. [penalty](prior/penalty) verifies the two associated color bounds `p8` and `t1`.
- `python3 -B prior/spectrum/verify.py` runs just the interval calculation. The [714 intervals](prior/spectrum/mixed.tsv) are listed by their exact rational endpoints in the first two columns. Python reconstructs them and C++ checks the fixed set in rescaled coordinates. The larger set in `outer.tsv` is used for a separate containment check.

The verification scripts check the finite inequalities. The deductions of stability and the equality cases use the recursive argument in the proof.
