# A butterfly and an isolated vertex

F₃₉ consists of two triangles sharing a single vertex and one isolated vertex. Theorem 3.2 gives (25√10 − 70)/144 and asymptotic edit stability. The construction has two components, each a blowup of a four-cycle by four cliques.

From this directory run the following command with Bash, Python 3.10 or later, NumPy and g++ with C++17 and OpenMP. Leave Python assertions enabled. Each report is checked against the corresponding JSON file.

~~~sh
bash replay.sh 4
~~~

## Four-cycle and repair calculations

The verifier certificates.py enumerates all 12,346 graphs on eight vertices. It reconstructs the initial rational upper bound and the two inequalities used to choose the four-cycle. The factors for these are in certificates/F39.npz, good65.json.gz and selected-cut.npz. The initial upper bound alone is weaker than the exact value. The two additional inequalities give a set of mass above 0.65 with edit error below 0.00003.

The program global_repair.py verifies the vertex and pair estimates using rational bounds. It checks 5,781 boxes, retaining 1,534, and then checks a finer subdivision of 47,823 boxes. The program independent.py counts 4,317,184 rooted coefficients and reconstructs the cycle and repair counts separately. The additional exploratory bounds in the original notes are unnecessary for Theorem 3.2 and are omitted here.

## The joint inequality

For the butterfly B the required bound is p(B) + p(F₃₉)/6 ≤ 5/32. The data in butterfly.json.gz are the typed flags and rational Gram matrices from [Bodnár and Pikhurko’s public certificate for the complement of B](https://github.com/bodnalev/supplementary_files/blob/9802d313e351a6a8150e99ecc615337d7a9369c6/graph_inducibility/certificates/ind1.pickle), used in [Theorem 3.14](https://arxiv.org/html/2507.01596). The SHA-256 of the source file is f168005f3cc8c3441d062b3bf10c6c0a590d15c4dd8c25154cf8cec5c50c5f12.

The JSON record uses one common denominator. Each block gives the number of roots, the flag masks with the ordered roots first, and the integer upper triangle in row order. For i < j the edge ij occupies bit j(j−1)/2 + i. The verifier reads no pickle files. gram.py checks positive semidefiniteness by integer elimination and reconstructs each slack by averaging over all labellings. No slacks from the source are assumed.

The program butterfly.py subtracts the six-vertex term and rounds the slacks down as in the proof. It generates every one-vertex extension of each negative class. The numbers of negative classes at orders seven through thirteen are 5, 3, 4, 2, 1, 1 and 0. For a second enumeration using lift.cpp, install the nauty headers and library and run the following optional check.

~~~sh
python3 butterfly.py --cross-check
~~~
