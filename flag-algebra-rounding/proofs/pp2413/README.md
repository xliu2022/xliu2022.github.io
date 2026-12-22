# Packing density of 2413

Theorem 5.2 of *Flag Algebras, Codex, and an Expensive Workstation* gives the exact variational formula for $p(2413)=0.1047399550082001179\ldots$, the unique maximizing permuton and weak stability. These programs verify the finite calculations in the proof.

## Running the checks

Use Bash, Python 3.10 or later with NumPy, and GNU g++ with C++17, OpenMP, signed 128-bit integers and the undefined behavior sanitizer. Run the following from this directory with Python assertions enabled.

```bash
sha256sum -c SHA256SUMS
OMP_NUM_THREADS=4 bash replay.sh
```

On macOS the checksum command is `shasum -a 256 -c SHA256SUMS`. A successful full run ends with `PASS requested 2413 checks`. No SDP solver or network access is needed. The five stages run in order, using temporary directories for compilation. Several tests within a stage run concurrently.

## Stages

To repeat one stage, give its name to `bash replay.sh`. For example, `bash replay.sh contact` checks just the final step. The alias `--local` also selects this step.

| Stage | Checks |
| --- | --- |
| [base](base) | The path construction, lower bound, seven- and eight-point flag inequalities, support and scalar estimates. The rational input for the construction is [profile.txt](base/cert/profile.txt). |
| [structure](structure) | Ordinary and marked flags, point exchanges, four strips and the profile estimates. This stage also reads the profile in `base`. |
| [tail](tail) | The remaining part of each path, including 74 dual bounds and the associated grid calculation. |
| [first](first) | The first block, including nine further dual bounds. The grid checks also read [the preceding bounds](tail/results/axis.txt). |
| [contact](contact) | The weighted cut estimates and the exclusion of an excessively long first block. |

The `.npz` files hold numerical arrays for the exact checks. The programs reconstruct the two `axis.txt` tables and compare their grid computations with the four `.expected` files. Keep all five directories together. The measure-theoretic arguments, the reduction to paths and the deductions of uniqueness and stability are explained in the proof.
