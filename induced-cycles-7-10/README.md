# Inducibility of cycles of lengths seven through ten

This directory contains the finite calculations used to prove
$I(C_k)=k!/(k^k-k)$ for $k=7,8,9,10$. These calculations are independent
of the argument for long cycles. The certificates bound auxiliary quantities.
The passage from these bounds to the exact inducibilities uses a separate
combinatorial argument.

## Verification

Run the following command in this directory with Python 3.10 or later
and a 64-bit GCC or Clang installation supporting C11 and `__int128`.
The Python standard library suffices. No SDP solver is required.

```sh
python3 verify.py
```

Leave Python assertions enabled. To select a compiler, set `CC` to its
executable name or path, for example `CC=clang python3 verify.py`.
The program checks the SHA-256 digest of each compressed file and builds
the C verifier in a temporary directory. A successful run ends with

```text
All finite checks passed for C7, C8, C9 and C10.
```

To download only this directory, use a sparse checkout. For the version
cited in the paper, replace `HEAD` with the commit ID in the link.

```sh
git clone --filter=blob:none --no-checkout https://github.com/xliu2022/xliu2022.github.io.git cycle-checks
cd cycle-checks
git sparse-checkout set --no-cone '/induced-cycles-7-10/'
git switch --detach HEAD
cd induced-cycles-7-10
python3 verify.py
```

## What the certificates establish

Normalize vertex weights to have sum $k$. Sample an induced $k$-cycle
with probability proportional to the product of its vertex weights.
Let $a_i$ be the total weight of vertices that can replace the vertex
at position $i$ while preserving the induced cycle in its given order.
Write

$$
m_C=k-\sum_i a_i,\qquad U_C=\sum_i\frac{(a_i-1)^2}{a_i}.
$$

The last column gives strict bounds along maximizing sequences.

| Cycle | Data | Graphs up to isomorphism | Quantity bounded | Upper bound |
| --- | --- | ---: | --- | ---: |
| $C_7$ | [flag8.json.gz](flag8.json.gz) | 12,346 | $\limsup\mathbb E m_C$ | $0.000096$ |
| $C_8$ | [path8.json.gz](path8.json.gz) | 12,346 | $\limsup\mathbb E m_C$ | $0.001046$ |
| $C_9$ | [p8-only.json.gz](p8-only.json.gz) | 12,346 | $\limsup\mathbb E m_C$ | $0.008829$ |
| $C_{10}$ | [p9-only.json.gz](p9-only.json.gz) | 274,668 | $\limsup\mathbb E(m_C+U_C)$ | $0.194790$ |

[verify.py](verify.py) reads the integer Gram factors and checks the
exact rational maxima and their margins below the thresholds
$1/200,1/200,21/2000,1/5$, respectively.
[gram.c](gram.c) verifies coverage by summing orbit sizes, reconstructs
the root maps and averages the Gram products over all equal splits.
For an eight-vertex graph $H$, let $c$ and $z$ count the vertex deletions
that leave an induced $C_7$ and $P_7$, respectively. The objectives before
adding the flag terms are

$$
\frac{25c+3\mathbf1_{c=1}}{200},\qquad
\frac{192\mathbf1_{H\cong C_8}+z}{256},\qquad
\mathbf1_{H\cong P_8},\qquad
\mathbf1_{H\cong P_9}.
$$

Only the last objective uses nine vertices. The integer row width is at
most 1,100. At order nine each dot product is bounded in absolute value
by $1100(25\cdot10^6)^2<2^{63}$. Order eight uses signed 128-bit dot
products. For both orders the absolute totals are bounded by
$4\cdot9!\cdot1100(4\cdot10^{12})^2+9!(10^{12})^2<2^{127}$.

## Remaining finite checks

- [reduction.py](reduction.py) verifies the replacement and cut inequalities,
  the repair estimates for lengths seven through nine, and the balancing bounds.
- [words.py](words.py) enumerates the exceptional label assignments for ten
  positions. The three counts are 935, 16,700 and 180. It also checks the
  multiplicities of the labels at the ends of two defects.
- [check_criterion20ab.py](check_criterion20ab.py) uses directed integer
  arithmetic to bound the sum of the defect weight and the unclassified
  weight by $D+z<0.003$. The two cases visit 44,077 and 11,661 boxes.
