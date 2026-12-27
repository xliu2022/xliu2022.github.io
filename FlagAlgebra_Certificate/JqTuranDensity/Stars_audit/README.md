# Additional computational checks

From the parent directory run `python -I Stars_audit/recheck.py`. The driver first verifies the hashes in `Stars/SHA256SUMS.txt`. Leave the data and programs under `Stars/` unchanged when running the checks. To select checks, append one or more names from the first column. For example, `python -I Stars_audit/recheck.py audit_frame audit_charge` checks two parts of the order-three argument.

The programs use the certificate data in the adjacent Stars directory. Each selected program must finish successfully and produce the lines in its corresponding text file. The programs do not call the main verification driver. The comparisons do not require solving an optimization problem.

| Argument | Calculation |
| --- | --- |
| independent_j4 | Rational substitutions and Bernstein bounds for the variance inequality |
| frames | Enumeration with coverage.py, tie counts, integer scoring and orbit weights |
| audit_transition | Replacement transitions and the main pair bound for Fano frames |
| audit_j5 | Frame geometry, selectors, changes of roots and scalar estimates |
| audit_frame | Residuals in the three certificates for finding a frame |
| audit_charge | Representative choices, edge deletions and orbit coverage |
| audit_marked | Marked inequalities at orders three through five and the partition constants |
| links | Matrix signs, pattern projections, scalar inequalities and sampling estimates for Theorem 1.3 at order seven |
| large | Arithmetic at order eight and polynomial signs for every integer order at least nine |

At order two the additional calculation covers the main argument with k = 36. The alternative argument with k = 40 is checked by verify_top.py in the main package. These computations share input data with the main checks and cover only the steps described above.
