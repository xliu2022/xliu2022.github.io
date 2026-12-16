# The diamond and an edge

In Theorem 3.3, F₄₈ is the disjoint union of a diamond (K₄ with one edge removed) and an edge. Its inducibility is 125/576. For sufficiently large n the unique extremal graph up to isomorphism consists of two disjoint balanced complete six-partite graphs of orders ⌊n/2⌋ and ⌈n/2⌉.

Run from this directory with Bash, Python 3.10 or later with NumPy and assertions enabled, and g++ with C++17, OpenMP and signed 128-bit integers. The argument is the number of threads.

~~~sh
bash replay.sh 4
~~~

* The flag inequality finds a partition using two disjoint triangles with no edges between them. The 170 blocks in seed.npz certify this auxiliary inequality. Two integer computations use hosts.g6 and all_flags.json.gz to check all 12,346 graphs on eight vertices. Both find the same largest coefficient, strictly less than −10⁻⁹. There are no tight graphs for this auxiliary inequality.
* The grid computation in root.cpp and the adaptive check in check_boxes.py bound the rooted densities used to remove crossing edges.
* The program finite.py checks the loss and gain from deleting those edges, the 104 alternatives to the part counts (6,6), the vertex and pair tests, and 60 finite comparisons. Counts of at least 15 parts are covered by a common bound. The program audit_finite.py independently checks local and finite-order calculations.

The asymptotic upper bound uses the partition inequality together with the structural argument in the proof. These computations give no numerical threshold for the finite result.
