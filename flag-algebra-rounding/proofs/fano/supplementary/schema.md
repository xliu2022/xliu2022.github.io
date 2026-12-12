# Certificate encoding

The file is gzip-compressed UTF-8 JSON. All nonintegral numerical data are rational strings, such as `"3/25"`; no coefficient is a floating-point number.

## Mixed structures

For k vertices numbered 0,...,k-1, bit positions are all unordered vertex pairs in lexicographic order, followed by all unordered triples in lexicographic order. A set bit records presence of that graph pair or hyperedge.

For a rooted flag the first r vertices are roots, in their prescribed order. Root-preserving isomorphisms fix these vertices individually and may permute the other vertices.

## Fields

- `version`: 1.
- `order`: 6.
- `x`: `"21/25"`.
- `y`: `"3/25"`.
- `hosts`: 804 representative mixed-structure masks on six vertices.
- `shadow`: 16 records `[four_vertex_mask, rational_coefficient]` giving the signed multiplier A.
- `edge`: five records `[three_vertex_mask, nonnegative_rational_coefficient]` giving the multiplier B.
- `blocks`: eight records, each containing `roots`, `size`, `flags`, and `gram`. The upper triangle is stored row by row: Q00,Q01,...,Q0,d-1,Q11,...,Qd-1,d-1.

The root type is read from the first r labels of every flag. The verifier asserts that it is constant within each block and that the flags are admissible and distinct up to root-preserving isomorphism.

## Host coefficients

For each six-vertex host, average uniformly over its distinct labelled representatives. Let e be the indicator of triple 012 and s the indicator of graph pair 01. Read the coefficient of A on the remaining vertices 2345, and the coefficient of B on 345.

For a block (r,k), the left flag uses labels 0,...,k-1. The right flag uses roots 0,...,r-1 and free labels k,...,2k-r-1. Read the corresponding Gram entry; use zero if either flag is absent from the coordinate list. When 2k-r=5, label 5 is unused.

The slack of the host is the negative of the averaged expression

    (e-3/25)*(1+B_on_345) + (s-21/25)*A_on_2345
      + sum_over_blocks Gram_entry(left_flag,right_flag).

Every slack is nonnegative. It vanishes exactly on the Fano support, and every positive slack is larger than 1/5000.

Averaging over distinct labelled representatives is identical to averaging over all 6! permutations, because all orbit elements have the same stabilizer size. Rooted quadratic averages include the probability of the specified labelled root type; there is no further normalization factor to insert.

The stored coefficients therefore imply, in every convergent sequence,

    (3/25-y)*(1+B) = S + (x-21/25)*A + sum_J c_J*p(J),

where S is the sum of eight nonnegative averaged quadratic forms. The replacement of independent extensions by disjoint extensions has vanishing error as the number of vertices tends to infinity.

## Fano support

The verifier uses the Fano lines

    012, 034, 056, 135, 146, 236, 245.

Part weights are 2/10 on 0,1,2 and 1/10 on the other four parts. It enumerates six-vertex part multisets and multiplies their probabilities by the corresponding multinomial coefficients. All seven parts have positive weight, so the resulting support includes every mixed six-vertex class occurring in any Fano blowup.

## Positive semidefiniteness

After clearing a common positive denominator, the verifier uses fraction-free symmetric elimination. Positive pivots reduce to Schur complements, and a zero pivot is accepted only when all remaining entries in that row vanish. Divisions are checked to have zero remainder. The verified ranks are 10,9,25,33,31,28,35,32.
