# The house and an isolated vertex (Theorem 3.15)

The target is $F_{44}=\overline{P_5}\sqcup K_1$. Let $D$ be the complement of the iterated balanced blowup of the Johnson graph $J(6,3)$. The extremal graphon consists of two disjoint copies of $D$ with weights $x$ and $1-x$. The number $x>1/2$ is determined by the unique root $q=x(1-x)$ in $(0,1/4)$ of

$$
18925656q^2-24776978q+2925661=0.
$$

With $h=720/7619$ and $g=197523360/24380792381$, the value is

$$
I(F_{44})=g(x^6+(1-x)^6)+6h(x^5(1-x)+x(1-x)^5)=0.0408541203371268687\ldots.
$$

The theorem gives uniqueness up to cut distance zero and a sharp exponent of $1/4$ for edit stability. The programs check the finite inequalities used in the argument. The report outlines the additional arguments for equality and stability in graphons.

## Running the checks

To check the seven-vertex certificate alone, run the following command from this directory. Only 64-bit Python 3.10 or later, NumPy, [the verifier](pentagon/seven/verify.py) and [the certificate](pentagon/seven/seed.npz) are needed. Keep the two files together and leave Python assertions enabled.

~~~sh
python3 -B pentagon/seven/verify.py
~~~

The final line is **C5 SEED PASS**. To run the scalar, degree, pentagon and repair checks together, keep this entire directory, install SciPy as well and run `bash pentagon/replay.sh`. This also recomputes the seven-vertex scores by grouping flags.

The full check uses the adjacent [five-vertex path files](../paths/p5). Keep both directories in their original positions. Use a Unix-like system with Bash, gzip, cmp, a writable temporary directory and a C++17 compiler supporting OpenMP and 128-bit integers. The default compiler is `g++`. Set `CXX` to the compiler executable if necessary. No SDP solver is needed.

~~~sh
sha256sum -c SHA256SUMS
OMP_NUM_THREADS=4 bash replay.sh
~~~

On macOS, use `shasum -a 256 -c SHA256SUMS` for the first command and GNU g++ with OpenMP for the second. The full run ends with **F44 finite checks passed**.

## What is checked

| Files | Role |
| --- | --- |
| [Scalar calculation](pentagon/scalar.py) | Count 2,520 induced paths and 720 induced cones over a path in the Johnson graph. Check the two densities, the optimizing quadratic and the contraction and equality identities. |
| [Global estimates](global) and [template counts](stationary/struct) | Verify the degree, weight, one-vertex and pair estimates used in the component and local stability arguments. |
| [Component split](disconnect) | Recompute the two cut certificates, each with 169 blocks on all 12,346 eight-vertex graphs up to isomorphism. Check the inequalities fixing the range of the larger component and its weighted objective. |
| [Relative degrees](pentagon/analytic) | Check nine certificates on 5,096 rooted seven-vertex graphs. They exclude degrees outside $(0.34,0.76)$ in the normalized larger component. |
| [Pentagon](pentagon/seven) | Test the 39 flag blocks on 1,044 unlabelled seven-vertex graphs. All $1{,}044\cdot7!=5{,}261{,}760$ orderings together cover the $2^{21}$ labelled graphs. |
| [First-level repair](pentagon/gate) and [local comparisons](weighted/local) | Recompute the row and pair estimates for the same partition, including the 259 intervals in the repair argument. |

The pentagon is taken in the **complement** of the normalized larger component. Its five adjacencies give 25 allowable words identifying 20 classes. Let $f$ be the density of incorrect ordered pairs between assigned classes, $z$ the unassigned mass and $s$ the sum of squared deviations of the class masses from $(1-z)/20$. The two evaluations give the same strictly negative maximum at graph index 317 (starting at zero),

$$
-\frac{6451212340601808465952470913}{13263556235424539102467494180500275200}.
$$

This gives a pentagon with $f+0.28z+1.08s<0.000170$. The repair calculation allows the same expression to be at most $0.000180$. These comparisons use rational arithmetic.
