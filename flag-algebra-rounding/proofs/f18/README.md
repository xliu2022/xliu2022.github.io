# A triangle with two leaves and the graph F₁₈

In Theorem 3.2, H is a triangle with two leaves attached at the same vertex and F₁₈ is H with an isolated vertex. The two inducibilities are 6/25 and (20√10 − 56)/75. Both problems are perfectly stable with respect to the families with variable class sizes.

From this directory, run the following command with Bash, Python 3.10 or later, NumPy, g++ with C++17 and OpenMP, and GMP with its C++ headers. The argument sets the number of worker threads. Leave Python assertions enabled.

~~~sh
bash replay.sh 4
~~~

The files in five and six give the two certificates over the rationals and the field obtained by adjoining √10, respectively. Each directory includes the Gram factors, the exact corrections and the predicates for the conditional inequalities. The entry for H bounds p(H) + 3p(F₁₈)/4. The second certificate bounds p(F₁₈) directly.

- templates.py counts copies and enumerates the supports from integer partitions. pairs.py checks the losses from changing a pair.
- verify.py and sixcheck.py use Python integers and NumPy object arrays. The C++ programs enumerate flag products and the conditional terms. The final check matches all 83 and 236 tight graphs to the two constructions among the 12,346 eight-vertex graphs.
- repeat.py runs the independent C++ reconstruction with GMP. It compares the first set of slacks byte for byte and checks the second set against the digest and complete list of tight graphs. This last step is the only one requiring GMP.

To run just the primary checks, use python3 templates.py, python3 pairs.py and python3 verify.py --threads 4. The numerical search and an SDP solver are unnecessary.
