# Packing the permutation 1342

Theorem 4.4 determines the packing density of 1342. The seven squares have relative vertical ranks 1, 3, 5, 7, 6, 4, 2. The first is recursive, the next five are increasing and the last consists of decreasingly ordered increasing segments. This construction is due to [Sliačan and Stromquist, Figure 6](https://doi.org/10.23638/DMTCS-19-2-3).

The density is the unique root of [the degree-144 polynomial](results/p1342.json) between 0.198836597027 and 0.198836597028. Its 145 integer coefficients are stored in ascending degree order. [The coordinate certificate](results/coordinates.json) gives an isolating interval and rational functions for the block weights. The proof establishes a unique limiting permuton and stability in the proportion of pairs ordered differently. It gives no effective rate or list of exact finite maximizers.

## Running the checks

From this directory, run the following with Bash, Python 3.10 or later, NumPy, python-flint and GNU g++ supporting C++17, OpenMP and signed 128-bit integers. Keep assertions enabled. No optimization solver or network access is needed.

~~~sh
bash replay.sh 4
~~~

The argument sets the number of OpenMP threads and the default number of processes for the resultant. Use CXX for an alternate GNU compiler, RES_JOBS to limit the number of processes, or FLINT_PYTHON if python-flint is in another Python environment. The final line should read “PASS 1342 packing density and stability”.

## Proof and files

The page ranges below refer to the combined proof in the manuscript archive. Earlier drafts are included there as sources for individual lemmas. The initial eleven pages contain the global result.

* Pages 12–16. The two flag enumerations in structure/lib check the mid and near certificates on all 5,040 permutations of length seven. Two simplex subdivisions and the local Hessian test certify the unique maximum in the seven-square family.
* Pages 17–26, Sections 1–3. The programs cap.py and bounds.py in structure verify estimates for the highest increasing block. Both enumerations in certify.py check s3.npz at both endpoints of the packing-density interval. They bound the sum of the densities of 3142, 3241, 4132 and 4213 by 0.00002126 at a maximum.
* Pages 27–41, Sections 1–10. The rigidity directory contains the endpoint, layer and cut estimates, including independent interval calculations and finite counting checks.
* Pages 1–11. The global and independent C++ programs use different coordinates and arithmetic grids. They visit 1,033,722 and 2,242,392 nodes. The identities program checks polynomial counts and 2,520 weighted samples. The two coverage arguments use the same mathematical lemmas.
* The algebra program calls isolate.py for exact root isolation and a Rabin test modulo 31. It checks all seven stationarity equations, verifies irreducibility over the rationals and evaluates the resultant at 145 distinct integers. This copy uses python-flint for integer polynomials in place of the SageMath interface in the proof notes.

The replay script runs the computations used by the global proof directly from the unpacked directories. The earlier conditional results, their auxiliary searches and optional weaker certificates are omitted. The checks cover the finite calculations. The variational and limiting arguments are in the proof.
