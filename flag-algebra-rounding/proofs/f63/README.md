# A diamond with a pendant path (Theorem 3.16)

The edges of $F_{63}$ are $01,02,03,05,12,13,45$. The construction has two rows of five independent sets. Distinct sets are joined completely exactly when they share a row or a column. The two rows have weights $(c,a,a,a,a)$ and $(0,b,b,b,b)$, so nine cells have positive weight.

Let $t$ be the unique root in $(1.50826,1.50827)$ of

$$
6t^7-18t^6+14t^5+47t^4-150t^3+184t^2-126t+39=0.
$$

The optimal weights are

$$
a=-\frac{16t^3-26t^2+26}{2t^5-86t^4+48t^3+119t^2-122t-91},\qquad b=ta,\qquad c=1-4a-4b.
$$

The resulting graphon $U_*$ is the unique maximizer up to cut distance zero. The exact limiting density is

$$
I(F_{63})=L=8640ab^2(a^3+a^2c+ab^2+ac^2+b^2c)=0.08991073600177990580\ldots.
$$

The theorem also gives $\delta_1(W,U_*)=O(\sqrt{L-p(F_{63},W)})$. The value for each finite order remains open. This directory verifies the finite calculations. The report outlines the additional variational, compactness and stability arguments.

## Running the checks

Run the commands from this directory. The [formula check](defect/exact.py) by itself requires Python 3.10 or later and SymPy.

~~~sh
python3 -B defect/exact.py
~~~

It enumerates all embeddings with repeated cells allowed and checks that the three auxiliary graphs are absent even when all ten cells have positive weight.

For a full replay keep the directory structure intact. Use 64-bit Python 3.10 or later with assertions enabled, NumPy, SciPy and SymPy. You also need Bash, gzip, a writable temporary directory that allows execution, and a C++17 compiler with OpenMP and 128-bit integers. The default is GNU g++. Set *CXX* to the compiler executable if necessary. No SDP solver or precomputed search cache is needed.

~~~sh
sha256sum -c SHA256SUMS
OMP_NUM_THREADS=4 bash replay.sh
~~~

On macOS use `shasum -a 256 -c SHA256SUMS` for the first command and a GNU compiler with OpenMP for the second. To compare the Gram contributions in [joint/verify8.py](joint/verify8.py) and [defect/audit8.py](defect/audit8.py) row by row against a separate Python integer evaluation, run the following in place of the default replay.

~~~sh
OMP_NUM_THREADS=4 bash replay.sh --scalar
~~~

Both runs end with **F63 finite checks passed**.

## What the programs verify

| Files | Calculation |
| --- | --- |
| [Weight optimization](five/old) and [formula](defect/exact.py) | Check the 15,120 ways to order ten weights up to grid symmetries, the stationary weights, the local quadratic loss and the count of induced copies. |
| [Initial upper bound](five/eight) and [degrees](five/cuts) | Check the first eight-vertex bound and exclude the two degree ranges outside $(0.295,0.699)$ with 13 rooted certificates. |
| [Marginal densities](branch/marg), [edge density](branch/check.py) and [coefficient bounds](branch/stats) | Restrict the densities of an edge, an induced three-vertex path and a triangle in a maximizer. The seven-vertex graph list is shared by the verifiers. |
| [Additional inequalities](joint/poly) and [joint bounds](joint/joint.py) | Add eight supporting inequalities and use [seven-vertex](joint/verify7.py) and [eight-vertex](joint/verify8.py) certificates to bound all three densities, the objective and the auxiliary quantity $Q$. |
| [Local estimate](joint/localgap.py), [weights](six/repair) and [pair counts](five/local) | Check the constants giving $p(F_{63},W)+10^{-4}\delta(W)\le L$ when the minimum ordered edit distance $\delta(W)$ to the family of all ten-cell grids is at most $10^{-5}$. |
| [Three marked vertices](joint/station) and [integer evaluation](branch/audit) | Recompute the neighborhood changes and flag products. The C++ checks use the labelled counts in [six](six). |
| [Final certificates](defect/cert) and [sign combinations](defect/close.py) | Verify 48 seven-vertex certificates on 1,044 graphs and eight eight-vertex certificates on 12,346 graphs, in each case up to isomorphism. |
| [Assignment to cells](branch/local) | Use a seven-vertex graph consisting of two cliques of orders four and three joined by a matching of size three. Two programs check all 32,768 extensions by two vertices. |

## From the certificate error to equality

Let $J$ be a paw and an isolated vertex, and let $B$ be $K_5$ with two incident edges deleted. Set $Q=p(J,W)+\frac32p(B,W)+p(2K_3,W)$. The [eight inequalities](defect/audit8.py) at a maximizer contain deviations of three densities from rational reference values. The [seven-vertex bounds](defect/audit7.py) give [two-sided intervals](defect/intervals.json) for the coefficients. For each sign pattern of the deviations, a convex combination makes all three contributions nonnegative.

The remaining error is strictly less than $10^{-14}$ and the coefficient of $Q$ is at least $0.004$. Thus $Q<2.5\cdot10^{-12}$. The seven-vertex marking argument gives

$$
\delta(W)\le \frac{7Q}{0.00422195}<4.15\cdot10^{-9}<10^{-5}.
$$

The local estimate now forces $\delta(W)=0$ and $p(F_{63},W)=L$. The numerical error is retained throughout. The exact comparisons in [close.py](defect/close.py) use the fractions verified in the preceding steps.
