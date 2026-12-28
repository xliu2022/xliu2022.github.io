# The polynomial certificate for J(6,3)

Let S consist of the 2,520 five-sets inducing paths in the Johnson graph. For nonnegative weights x with sum s, the certificate proves

```text
s [6(s^5 − sum_i x_i^5) − 7619 sum_{T in S} product_{i in T} x_i] ≥ 0.
```

Run `python3 -B johnson.py` in this directory with `johnson.json` alongside the script. This check uses the Python standard library. The code orders triples from {0,…,5} lexicographically and represents multisets by nondecreasing tuples of coordinate indices.

The verifier regenerates the induced paths and the 1,440 symmetries used in the identity. The strict lower triangle and zero row sums determine each symmetric matrix. The verifier checks the coefficient sums on 272 orbits of degree-six monomials and certifies the matrix bounds by integer residual inequalities. The common denominator is 508800000 and the lower bound on the orthogonal complement of the constants is 156 after division by this denominator.
