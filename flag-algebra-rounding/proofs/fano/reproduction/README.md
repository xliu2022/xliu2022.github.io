# Certificate reconstruction

Run the following commands from the directory containing both `supplementary/` and `reproduction/`. Keep the three subdirectories of `reproduction/` together because the scripts share the original certificate, Fano kernel bases and coefficient counts.

## From the saved solution

Use a Python environment with the packages listed in `requirements-rounding.txt`. The tested versions are recorded in [reconstruction_environment.json](reconstruction_environment.json).

```sh
python3 -m pip install -r reproduction/requirements-rounding.txt
python3 reproduction/round2_certificate/exact_round.py mixed8
python3 supplementary/verify.py reproduction/round2_certificate/mixed8-exact.json.gz
```

The rounding script reads the saved eight-block numerical solution, projects it onto the Fano equalities and writes exact rational Gram matrices. The published verification file is `supplementary/certificate.json.gz`.

## A new numerical search

The reduced semidefinite program uses Clarabel through CVXPY. From the same directory run

```sh
python3 -m pip install -r reproduction/requirements-search.txt
python3 reproduction/round2_certificate/reduced_sdp.py --blocks 0,1,6,11,13,14 --root3 1,3 --interior --out rerun
python3 reproduction/round2_certificate/exact_round.py rerun
python3 supplementary/verify.py reproduction/round2_certificate/rerun-exact.json.gz
```

Solver versions and tolerances may change the numerical result. The verifier also checks the quantitative bounds used for stability in the paper.

## Original search

The [original search](cancellative_084/) includes the C++ host enumerator, the search script, the 18-block certificate and its verifier. The recorded environment used [Bodnár's SageMath branch](https://github.com/bodnalev/sage/tree/9c18607533e94d9f788b0e56d2e2d2e52f705620), SageMath 10.5.beta7, CSDP through csdpy 0.1, NumPy 1.26.3, SciPy 1.12.0, a C++20 compiler and nauty's geng. In that environment run

```sh
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=4 sage --nodotsage -python reproduction/cancellative_084/solve.py 6 --edge-only --exact-fano --denom 1000000 --out reproduction/original-rerun
python3 reproduction/cancellative_084/verify.py reproduction/original-rerun/n6-edge-fano.json.gz
```
