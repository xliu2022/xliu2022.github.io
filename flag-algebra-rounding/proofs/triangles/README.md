# Triangle-degrees and tetrahedron coverings

```sh
python3 certificate/verify.py --jobs 2
python3 construction/verify.py
python3 construction/verify_54.py
```

Use Python 3.10 or later with NumPy. The equality theorem in Section 5 of the main paper uses homogeneous densities. At order 54 the binomial threshold requires 1007 edges. The deletion construction checked by `construction/verify.py` has maximum triangle-degree 420. The finite argument in that section gives the exact minimum 399 and classifies the minimizers. Its proof is combinatorial. The separate script `construction/verify_54.py` checks the integer inequalities and examples from both families.

