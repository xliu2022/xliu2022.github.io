# A paw and an isolated vertex

In Theorem 3.3, J is a triangle with a pendant edge together with an isolated vertex. Its inducibility is 5/32. The two components of the extremal graphon are clique blowups of a four-cycle. Their weights are (3 ± √3)/6 and the four cliques within each component have equal weight.

Run from this directory with Bash, Python 3.10 or later with NumPy and assertions enabled, and a C++17 compiler with OpenMP, 64-bit long and the GMP development headers (including gmpxx.h). The default compiler is g++. Set CXX to select another compiler. The argument is the number of threads.

~~~sh
bash replay.sh 4
~~~

The inputs are the graph6 catalogue, flag tables, integer factors and rational corrections. The two checks use the same certificate. The C++ programs use GMP for exact integers. The second reconstruction uses Python integers and fraction-free elimination. No solver or SageMath installation is needed.

* The first check verifies the 13 positive semidefinite blocks, groups equivalent orders and tests all 12,346 eight-vertex graphs. The second rebuilds the matrices independently and enumerates all 497,790,720 orders. Both tables of slack numerators must agree byte for byte with the decompressed slacks.txt.gz.
* Exactly 99 graphs have slack zero. Each remaining slack exceeds 1/110000. The program structure.py checks the support, the density on all 32,768 ordered class samples, and the 256 possible one-vertex extensions of the eight representatives.
* The program pairs.py gives rigorous interval bounds for the loss from changing a pair in each of seven orbits. Every lower bound exceeds 13/1000.

Perfect stability allows the clique sizes to vary. In a sufficiently large extremal component of order m the two opposite pairs have totals differing by √(2m) + O(1).
