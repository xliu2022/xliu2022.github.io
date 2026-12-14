# A five-clique minus an edge and an isolated vertex

Theorem 3.2 gives I(F₅₂) = 175(5√10 − 14)/1536 and perfect stability for the disjoint union of two complete eight-partite graphs. The five-vertex input is [Liu, Pikhurko, Sharifzadeh and Staden, Theorem 1.5](https://doi.org/10.1112/jlms.12777).

From this directory run the following command with Bash, Python 3.10 or later and g++ with C++17 and OpenMP. Leave Python assertions enabled.

~~~sh
bash replay.sh 4
~~~

The proof uses a gap in the possible degrees and a weight transfer argument. The program verify.py recomputes the rational inequalities for the degree gap, gains from deleting edges, second derivatives and one-vertex estimates. It checks all eight residue classes in the rounding argument and compares the output with verified.json.

The program count.cpp starts from the edge list of F₅₂. It checks 33,554,432 rooted samples, 65,536 binary neighborhood profiles and 16,777,216 assignments to the sixteen classes.

For all sufficiently large orders n, both components are balanced internally. If m denotes the larger component size and a the larger limiting proportion, the rounding calculation restricts m − an to the open interval (−4, 4.5), giving at most nine candidates. The argument does not specify a threshold for n.
