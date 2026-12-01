INDEPENDENT CHECKS ACCOMPANYING VERSION 18

Run from the extracted quantum_permutation-18 directory:

  python3 -B audit/check_twist_semantics.py
  python3 -B audit/check_degree8_primitives.py

The input paths are resolved relative to each script, so the commands also
work from another directory when given the appropriate script paths.
Neither script modifies the manuscript or any program in ../code.
The matching .log files contain the combined stdout and stderr of fresh
version-18 runs. Both runs completed successfully.

REQUIREMENTS

check_twist_semantics.py uses only the Python standard library.
check_degree8_primitives.py requires Python 3, NumPy and SciPy because it
imports functions from ../code/degree8_n7.py. The recorded runs used
Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0.

SCOPE

check_twist_semantics.py checks:
- The symmetric C2-cocycle example in exact rational arithmetic: the
  original permutation coefficient need not remain an idempotent under
  the induced two-sided product.
- The V4 representative used in ../code/rank_matrices.py: its restrictions
  to the coordinate axes are trivial and its alternating class is
  nondegenerate.
- The Aff(9) diagnostic: an order-eight Singer matrix reverses the
  nontrivial alternating form. This detects the obstruction to identifying
  an arbitrary near-group fiber functor with the ordinary one.

check_degree8_primitives.py checks:
- 1,552 contraction configurations against an independent union-find on
  individual legs, including the output partitions and closed-loop counts.
- Three full quadratic polynomial calculations, the first contraction
  retaining all intermediate partitions, and two full second-contraction
  cubic calculations against direct exact-integer coefficient sums.
- Batched row ranks and membership against independent integer Gaussian
  elimination, plus exact accumulation at the audited maximum lengths.
- Reconstruction of the degree-eight linear kernel, every leg-sum and
  adjacent merge, the rotation eigenvectors, and the normalization giving
  sectors (13,5,10,5,12,5,10,5). Its even sectors are (13,10,12,10).

These are targeted supplementary checks. They do not rerun the full
degree-eight nonlinear elimination, reproduce the final quartic rank, or
prove or rerun the cited half-turn theorem. The even-sector restriction
still uses that theorem. The complete original elimination and its retained
output remain in ../code/degree8_n7.py and ../code/degree8_n7.out.
The sampled contraction checks do not exhaust every diagram used there.
