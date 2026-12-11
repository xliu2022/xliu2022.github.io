# A local minimum in the feasible region of cancellative triple systems

Computational materials for the paper by Xizhi Liu. At limiting shadow density 21/25, the maximum edge density of a cancellative triple system is 3/25. The exact certificate also identifies the 19 six-vertex configurations that can occur at equality.

## Verify the certificate

Download [verify.py](supplementary/verify.py) and [certificate.json.gz](supplementary/certificate.json.gz) into the same directory. With Python 3.10 or later, run

```sh
python3 verify.py certificate.json.gz
```

The verifier uses the Python standard library and exact arithmetic. It enumerates all 286,410 labeled admissible six-vertex pairs, checks all 804 isomorphism classes and eight positive semidefinite matrices, and compares the zero coefficients with the Fano blowup configurations.

The SHA-256 digest of the compressed certificate is

```text
c86ae8c62b0443d3fb5f09c5afbaf493d6404c2f9d9beb8c15792b075f925489
```

[Verification output](supplementary/verification.log) · [All 804 coefficients](supplementary/all-slacks.csv) · [The 19 equality configurations](supplementary/tight-six.csv) · [Certificate format](supplementary/schema.md)

## Reconstruct the certificate

The [reproduction instructions](reproduction/README.md) give the commands for recovering the rational certificate from the saved numerical solution and for repeating the optimization. The [checksum manifest](SHA256SUMS) covers the published files.
