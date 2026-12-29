# F₄₆ and the line graph of K₈

These files verify the finite computations for Theorem 3.17 of *Flag Algebras, Codex, and an Expensive Workstation*. The target has edges 01, 02, 03, 13, 15 and 45. A copy is an unordered six-set inducing this graph.

Each vertex of the line graph of K₈ represents a pair of symbols from an eight-element set. Two vertices are adjacent precisely when the pairs intersect. There are 40,320 induced copies of F₄₆ among the 28 vertices. Iterating the balanced blowup gives

$$
I(F_{46})=\frac{6!\,8!}{28^6-28}=\frac{38\,400}{637\,421}.
$$

The theorem gives uniqueness up to zero cut distance and asymptotic edit stability. For an $n$-vertex graph with $n\ge 6$, the real upper bound on the number of copies is $8!(n^6-n)/(28^6-28)$. Equality holds exactly for the balanced construction of depth $k$ when $n=28^k$. The finite maximum for other orders does not follow by rounding this bound.

## Running the checks

Run these commands in this directory. Use a 64-bit system with Python 3.10 or newer, NumPy, and GNU `g++` with C++17, OpenMP and 128-bit integer support. Keep Python assertions enabled. Allow about 2 GiB of free space in a temporary directory where programs can run. The replay works offline and needs no SDP solver.

```sh
sha256sum -c SHA256SUMS
OMP_NUM_THREADS=6 ALT_THREADS=4 python3 -B -u replay.py
```

On macOS use `shasum -a 256 -c SHA256SUMS` for the first command and make sure `g++` invokes GNU C++. The [driver](replay.py) builds the C++ programs and removes the temporary tables when finished. Adjust the thread counts to suit your machine. A complete run ends with

```text
PASS for F46 local inequalities and global seven-cycle certificate
```

The arguments `local` and `flags` select individual stages for testing. Run without arguments to include the cross-check between the two stages.

## What the programs verify

* **The initial partition.** [The flag algebra check](verify/short.py) uses [three certificates](cert/eight). The first two restrict the edge density to $(0.3908,0.4735)$. The third tests the partition from a marked induced seven-cycle and gives an ordered cross-class error probability below $3/25000$. The checks cover all 12,346 unlabelled eight-vertex graphs. [The marker check](verify/markers.py) enumerates 1,176 ordered pairs of patterns and independently examines 3,160,576 one-vertex extensions. Both computations give the same 50 distinct nine-vertex records with an error. [Rational interpolation](verify/reassemble.py) recovers all 37,188 Bernstein coefficients.
* **Class masses.** [The polynomial identity](local/exactmass.py) uses the 197 rational positive definite matrices in [e6-fixed.npz](cert/mass/e6-fixed.npz). [The orbit enumeration](local/multiset.cpp) checks all 23,535,820 monomials of degree eight in 28 variables and their 1,806 orbits.
* **Correcting errors.** [The centered estimates](local/frobenius.py) reproduce [centered.json](cert/mass/centered.json) byte for byte. Independent ordered counts check the repair estimates. [The rooted checks](local/verify_core.py) use [split334.npz](cert/mass/split334.npz) and rational bounds. [The case analysis](local/charges.py) covers all 32,768 sets of pairs whose adjacency can change on six vertices.

The variational argument, the passage from the first partition to recursion and stability, and the characterization of equality in the finite bound are mathematical arguments in the proof. The programs check the identities, inequalities and enumerations used in those arguments.
