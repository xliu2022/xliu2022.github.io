# Inducibility of an oriented four-cycle with a chord

Section 3 of *Applications of flag algebras in extremal combinatorics* treats [Graph 27 of Bożyk, Grzesik, and Kielak](https://arxiv.org/pdf/2010.11664#page=16). The arcs are 12, 23, 34, 41, and 13. Vertices 2 and 4 are nonadjacent. The inducibility is 4/27, attained asymptotically by the circle with clockwise threshold 4/9.

## Verify the density and stability calculations

Run these commands in this directory. Use Python 3.10 or later, NumPy and a C++17 compiler with OpenMP. The first command uses g++ by default. Set `CXX` to choose a different compiler. The second command uses only the Python standard library.

```sh
python3 verify.py --workers 4
python3 check_or27.py certificate.json.gz
```

The two programs use the same [four-block certificate](certificate.json.gz). The [density verifier](verify.py) checks the positive factors with exact integers, checks the circular construction on 729 equally likely cases and enumerates all 21,480 six-vertex oriented graphs up to isomorphism. There are 209 tight inequalities, 21,271 strict inequalities and no negative slacks. To save all slack numerators in canonical order, add `--slacks slacks.txt`. See the [expected density output](density-result.json) for the common denominator and the SHA-256 digest of this table.

The [stability verifier](check_or27.py) checks the two blocks with two roots. It verifies eight column-space identities for the in- and out-degrees. Among the 126 flags rooted at an arc, 84 fail local transitivity. For each of them the corresponding unit vector occurs as a column of the matrix E. See the [expected stability output](stability-result.txt). The passage to edit stability uses the argument in the paper.

## Optional checks and reconstruction

With SageMath, NumPy and the Boost multiprecision headers, the following commands repeat the enumeration starting from a nauty catalogue and compare the two integer tables.

```sh
python3 verify.py --workers 4 --slacks slacks.txt
sage -python alternate/check.py --workers 4 --slacks alternate-slacks.txt
cmp slacks.txt alternate-slacks.txt
```

The circle accounts for 80 tight configurations. The [integer witness](face-witness.json) forces 126 more equalities. The four-block calculation imposes three additional equalities. To check the first two sets of equalities, use `sage -python circle_face.py --workers 4`.

To repeat the rounding, extract `graph27.cert` from the ancillary file `certificates.7z` of [arXiv:2010.11664v2](https://arxiv.org/abs/2010.11664v2). Its SHA-256 digest is `d3117dd7d7428102b4f1c9ced72776ef6370df3424307a06dae7713b05a790c4`. This step also uses SciPy.

```sh
sage -python rebuild.py graph27.cert rebuilt.json.gz --workers 4
python3 verify.py --workers 4 --certificate rebuilt.json.gz
```

Numerical choices during reconstruction can change the rational entries. The stability script checks the exact file in this directory by its SHA-256 digest.
