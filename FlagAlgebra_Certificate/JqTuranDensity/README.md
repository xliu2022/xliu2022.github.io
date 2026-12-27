# Turán densities of 3-uniform stars

Exact arithmetic checks for *Projective planes and the Turán densities of 3-uniform stars* by Wanfang Chen and Xizhi Liu.

[Verification of the computational inequalities](Verification.pdf) explains the flag identities, finite case analyses and error estimates. Numbers beginning with S refer to this note. Other numbers refer to the paper. The programs check the supplied certificates without an optimization solver. The paper proves the reduction to finite calculations, the characterization of equality and qualitative stability.

## Get the files

If you already have the supplement, work in the directory containing [verify.py](verify.py). To obtain just this folder from GitHub, run

```sh
git clone --filter=blob:none --no-checkout --depth 1 https://github.com/xliu2022/xliu2022.github.io.git stars-checks
cd stars-checks
git checkout HEAD -- FlagAlgebra_Certificate/JqTuranDensity
cd FlagAlgebra_Certificate/JqTuranDensity
```

## Run the checks

The recorded run used CPython 3.13.12 with NumPy 2.5.5, Numba 0.68.1 and llvmlite 0.50.0. From this directory in a POSIX shell, use Python 3.13 and the pinned [requirements](Stars/requirements.txt).

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r Stars/requirements.txt
.venv/bin/python -IB verify.py
```

[verify.py](verify.py) runs the following three steps in order, stops on a failed check and finishes with `All finite checks passed.` on success. To run a single step, choose its command.

```sh
.venv/bin/python -IB Stars/verify_all.py
.venv/bin/python -IB Stars_audit/recheck.py
.venv/bin/python -IB verify_induced.py
```

Keep assertions enabled. The first program produced the [recorded output](Stars/checks.txt). The second verifies the [input manifest](Stars/SHA256SUMS.txt), then runs nine additional checks against the recorded outputs. The [audit guide](Stars_audit/README.md) describes their coverage. See also the [audit summary](Stars_audit/recheck.txt). These tests share the supplied input data.

The third program, [verify_induced.py](verify_induced.py), checks the numerical estimates for Theorem 1.3 at orders two through six. It uses the coefficient lists and the residual bounds proved by the main verifiers. It checks the loss from degree errors at orders two and three, the sampling bound for thirteen active representatives, and the rounding estimates at orders four through six. Section 8 gives the argument that transfers a copy on words to a copy on vertices.

The main driver accepts any subset of `q2 q3 q45 q6 q7 q8plus`. Only the `q2` group of that driver uses NumPy and Numba. For example, the following runs all four checks for order three using the Python standard library.

```sh
python3 -IB Stars/verify_all.py q3
```

To reproduce only the strict upper bound for the star J₈, run the following command.

```sh
python3 -IB Stars/verify_all.py q6
```

The two programs in that group use the same integer certificate. They differ in the subdivision of the square, the expansion of event probabilities, the generation of orbits and the matrix elimination. Both check the arithmetic in the rounding argument. Section 5.3 explains why the resulting bound holds for every graph.

For the case q = 7 of Theorem 1.3, run both commands below. The first command checks the certificate and the scalar inequalities with ε = 7/232 + 10⁻⁷. The second checks the same data independently and sums the 57 conditioning factors in Section 8 to bound the probability of a bad triple.

```sh
python3 -IB Stars/verify_all.py q7
python3 -IB Stars_audit/recheck.py links
```

## Locate a calculation

Each directory link opens the relevant programs and data. The checks within one row can share inputs with others in the same directory.

| Paper | Note | Directory and verifier | Principal inputs and conclusion |
| --- | --- | --- | --- |
| Sections 3 and 4.1 | S1 | [q8plus](Stars/Flag/q8plus/) · `verify.py` | Compares the output with `certificate.txt`. Tests order eight directly and the Newton coefficients of 16 polynomials for all larger integer orders. |
| (3.21), (3.24), (4.20)–(4.22) and Section 8 | S2 | [q7](Stars/Flag/q7/) · `verify_q7.py` and `crosscheck_q7.py` | Checks `q7_certificate.json` and the estimates for Theorem 1.3 at order seven. The residual is zero at the balanced graph and costs less than 10⁻⁵ times the deficit. |
| (5.5), (5.11) | S3.1–S3.2 | [q45](Stars/Flag/q45/) · `check_both.py` | Checks the subdivisions and the identities with `cert4.json` and `cert5.json`. |
| Section 5.3 and (5.5), (5.11) | S3.1–S3.2 | [q6](Stars/Flag/q6/) · `verify.py` and `crosscheck.py` | Two implementations expand [cert6.json](Stars/Flag/q6/cert6.json), retain the signed balance term and check the rounding estimates for 43 representatives. |
| Sections 6.1–6.2 | S4 | [q3](Stars/Flag/q3/) · `check_numbers.py` | Checks scalar bounds for partial and final colors. |
| (6.13) | S4.1 | [q3](Stars/Flag/q3/) · `check_charge.py` | Uses `charge.json`, `orbits.json` and `low.json`. The minimum verified slack for each rule in the enumeration is 4948/10⁶. |
| (6.2), (6.19) | S4.2 | [q3](Stars/Flag/q3/) · `check_frame.py` | Uses `local.json`, `inner.json` and `frame.json` in succession to obtain a frame and bound the coloring error. |
| (6.20) | S4.3 | [q3](Stars/Flag/q3/) · `check_partition.py` | Checks the marked partition inequality from `cert3.json`, including all 56 matrix blocks. |
| (7.2) | S5.1 | [q2](Stars/Flag/q2/) · `verify_frames.py` | Uses `frames.json`. The maximum integer score over 4,761,764 tests including ties is −39,069,450 with denominator 105 × 10¹². |
| (7.5), (7.9)–(7.10) | S5.2 | [q2](Stars/Flag/q2/) · `check_variance.py` | Proves the two constraints incompatible by rational subdivision. |
| (7.13)–(7.15) | S5.3 | [q2](Stars/Flag/q2/) · `trans_check.py` | Checks `trans_top.json` on 744 orbits, including transitions and cliques of eligible representatives. |
| (7.19) | S5.4 | [q2](Stars/Flag/q2/) · `trans_zcheck.py` | Checks the pair estimate with `k = 36` using `trans_top.json`. |
| Alternative proof of (7.21) | [Optional note](Stars/Flag/q2/alternative.md) | [q2](Stars/Flag/q2/) · `verify_top.py` | Uses `trans_top.json` with `k = 40` for the exact density bound. The main argument uses `k = 36`. |
| Sections 5, 6 and 8 | S3.2, S4.2, S5.1 | [verify_induced.py](verify_induced.py) | Checks the small-order estimates for Theorem 1.3. |

## Files and compilation

Keep `Stars/` and `Stars_audit/` side by side. The included `.gitattributes` preserves the line endings of these files so that their checksums remain valid on checkout. None of the verification programs needs the manuscript source, a network connection or a TeX installation after the Python dependencies are installed.

To rebuild the note from [Verification.tex](Verification.tex), run the following command with a recent TeX Live installation.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error Verification.tex
```
