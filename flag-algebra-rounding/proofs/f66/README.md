# F₆₆ and an induced three-vertex path

In Theorem 3.2, F₆₆ consists of K₅ with two incident edges deleted, together with an isolated vertex. Its inducibility is (174/625)(10√10 − 28)/9. The two components of the unique extremal graphon have weights x and 1 − x, where x(1 − x) = (4 − √10)/6. Each has six cliques of relative sizes (1,1,2,2,2,2)/10. Two distinct cliques are joined completely unless they form one of the three consecutive pairs (1,2), (3,4), (5,6).

## Verification

The five-vertex input is the complement of the graph in the [first example of Section 3.1](../p3isolates). In the original proof notes, five/ refers to the sibling directory p3isolates/ in this collection. Check the top-level SHA256SUMS and run the five-vertex commands in the main guide before checking F₆₆. Keep the two directories together. The programs use the same graph catalogue, denominator and saved five-vertex slacks.

Run from this directory using Bash, Python 3.10 or later with NumPy and assertions enabled, and g++ with C++17, OpenMP and signed 128-bit integers. Allow 2 GB of temporary space. The argument is the number of threads.

~~~sh
bash replay.sh 4
~~~

1. The first check constructs lookup tables on seven and eight vertices, rebuilds Gram matrices using Python integers and counts the flag products. The second evaluates the ordered indicators directly. The eight-vertex catalogue contains 12,346 representatives.
2. The inequality rooted at an induced path has strictly positive slack on every host, with minimum above 0.000002. Each joint bound has the same 37 tight hosts after complementation. The proof uses the bounds with coefficients 3/25 and 169/200. The computation also checks the stronger minimum-degree hypothesis with coefficient 9/10.
3. The two remaining programs check the scalar estimates on 5,830 boxes, all 21 unordered class pairs within one component, and the Hessian on the tangent space. The last line should read “F66 exact replay passed.”

## Data

The partition search started with the numerical matrices in inexact_66.pickle from the WarwickProjects six-vertex computations. Only integer data enter the verification. The four NPZ files contain integer factors indexed by all_flags.json.gz. The three joint files use rows of h7.g6 and columns indexed by the degree of the distinguished vertex.
