# Theorem 3.13. The five-vertex path

Run `python3 -B -u verify.py` here with NumPy and Python assertions enabled. The [guide](../README.md) describes all three stages. The vertices of the Johnson graph are the triples of {0,…,5} in lexicographic order. The report uses {1,…,6}.

In the [eight-vertex calculation](anchor/check.py), write the adjacency of each vertex to the ordered pentagon with row indices (0,1,8,9,5) as a binary word. A pentagon vertex has one free bit, at its own position. The 25 accepted words determine 20 rows. The remaining seven leave a vertex unassigned. The flag calculation selects a pentagon for which the proportion of incorrect ordered cross-pairs plus 0.28 times the unassigned proportion plus 1.08 times the sum of squared deviations from the mean assigned proportion is less than 0.000223.

For i < j the bit index of edge ij is j(j−1)/2+i, starting at zero. The Gram vectors and one-root coefficients in the supplied data have denominator 10¹². A factor of 8! clears the flag averages.

The [local checks](local) cover the comparisons used to reassign vertices and correct pairs. The [polynomial certificate](weighted/johnson.md) bounds the number of paths using distinct classes.
