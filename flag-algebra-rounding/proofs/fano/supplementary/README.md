# Exact certificate for the point (21/25, 3/25)

This directory accompanies **A local minimum in the feasible region of cancellative triple systems**.

The certificate proves the limiting upper bound 3/25 at shadow density 21/25 for all admissible graph/triple-system pairs. Admissibility requires that every triple have all three graph pairs and that two triples sharing a pair have nonadjacent completion vertices. Every cancellative triple system with its shadow is admissible.

## Verification

Python 3.10 or later and its standard library suffice:

```bash
python3 verify.py certificate.json.gz
```

The verifier independently enumerates 286,410 labelled admissible six-vertex pairs, checks their 804 isomorphism classes, verifies eight rational positive semidefinite matrices, and checks all host coefficients by exact arithmetic. It asserts that the zero-slack classes are **exactly** the 19 classes occurring in a Fano blowup. No SDP solver, SageMath, NumPy, or FlagAlgebraToolbox is needed for verification.

To regenerate the human-readable tables:

```bash
python3 verify.py certificate.json.gz --tight-csv tight-six.csv --slack-csv all-slacks.csv
```

## Files

- `certificate.json.gz`: exact rational mathematical data.
- `verify.py`: independent standard-library verifier.
- `verification.log`: output from the final verification run.
- `tight-six.csv`: all 19 zero-slack structures, with graph pairs, triples, and exact Fano probabilities.
- `all-slacks.csv`: all 804 exact host slacks and Fano probabilities.
- `schema.md`: precise encoding and coefficient convention.
- `SHA256SUMS`: checksums of these files.

The finite-homogeneous form follows by applying the certificate to uniform blowups. If x=2|G|/n², y=6|H|/n³, and eta is the probability of a bad six-vertex type under independent sampling with replacement, then

    eta <= 5000 * (225 * max(3/25-y,0) + 376 * abs(x-21/25)).

At x=21/25, this gives y<=3/25 and (3/25-y)>=eta/1125000. The manuscript supplies the combinatorial arguments for stability and the exact equality statement.

The supplied verification is independent of numerical certificate generation. The search and rationalization source can be found in the separate `reproduction/` directory of the complete manuscript package.
